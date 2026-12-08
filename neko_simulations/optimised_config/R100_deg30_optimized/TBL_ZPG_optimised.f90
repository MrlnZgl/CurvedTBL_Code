! This is the f90 file used for R100_deg30 optimised case
! As intial condition a velocity profile of (1,0,0) in (tangential, wall-normal, spanwise) direction is applied.
! TO ensure the correct orientation, a rotation of the components in the curved section and the straight tail is required.
! This script is used for the the OPTIMISED simulation, meaning that the boundary condition at the top wall is read out from 'streamwise_slice_h24.csv' which contains the optimised velocities from the OpenFOAM simulation.
! If the geometry of the domain is changed, some parameters in this script have to be adopted,
! since the velocity profile is built based on the geometry.



module user
  use neko
  use trip
  implicit none

  type(trip_t) :: tripper
  logical :: enable_tripping

  !-----------------------------------------------------------------------------------------!
  ! trip stuff
  real(kind=rp), parameter :: Lz = 24.5_rp          ! Change this to z-dimension of the domain
  real(kind=rp), parameter :: delta_star = 0.325_rp ! displacement thickness of our inflow BL
                                                    ! this is based on the inflow d99 of 1 and d*/d99 ratio of around 0.325 for Blasius

  ! amplitude of tripping force
  real(kind=rp), parameter :: TIAMP   = 0.00_rp         ! time independent amplitude. set to zero
  real(kind=rp), parameter :: TDAMP   = 0.05_rp         ! amplitude of time dependent term. 
                                                        ! there is no guideline for this, but this was chosen for this specific example after trial and error
  ! location of the trip
  real(kind=rp), parameter :: SPOSX01 = 10.0_rp         ! 10*d99 downstream of inflow
  real(kind=rp), parameter :: SPOSY01 = 0.0_rp          ! wall
  real(kind=rp), parameter :: SPOSZ01 = 0.0_rp          ! z=0
  real(kind=rp), parameter :: EPOSX01 = SPOSX01         
  real(kind=rp), parameter :: EPOSY01 = SPOSY01          
  real(kind=rp), parameter :: EPOSZ01 = Lz         ! z_max=78*d99

  ! smoothing and spread of the tripping force
  ! Parameters SMTH*01 taken from Schlatter & Orlu 2012 doi:10.1017/jfm.2012.324
  real(kind=rp), parameter :: SMTHX01 = 4.0_rp * delta_star
  real(kind=rp), parameter :: SMTHY01 = delta_star      
  real(kind=rp), parameter :: SMTHZ01 = 0.0_rp          ! not needed, so set to zero

  ! rotation
  real(kind=rp), parameter :: ROTA01  = 0.0_rp          ! wall normal, so 0

  ! number of Fourier modes
  integer, parameter :: NMODE01 = Lz / (1.7_rp*delta_star)              ! Lz/(1.7* d*)
  
  ! time scale of the variations
  real(kind=rp), parameter :: TDT01   = 4.0_rp * delta_star / 1.0_rp    ! 4 * d* / Uinf

  ! additional parameters
  integer, parameter :: nline = 1               ! number of tripping lines
  logical, parameter :: LEXT01 = .false.        ! whether to extend the line
  
 ! Velocity profile from CSV
  integer, parameter :: max_csv_points = 10000
  real(kind=rp), allocatable :: csv_s(:), csv_u(:), csv_v(:), csv_w(:)
  integer :: csv_npoints = 0
  logical :: csv_loaded = .false.
  !-----------------------------------------------------------------------------------------!

contains

!=============================================================================!
  ! Register user defined functions (see user_intf.f90)
  subroutine user_setup(user)
    type(user_t), intent(inout) :: user
    
    user%initialize => initialize
    user%initial_conditions => initial_conditions
    user%dirichlet_conditions => user_dirichlet_conditions
    user%source_term => userf
    
    user%finalize => finalize
    user%compute => compute
    !user%mesh_setup => user_mesh_scale
  end subroutine user_setup

!=============================================================================!
  ! User-defined finalization routine called at the end of the simulation
  subroutine finalize(time)
    type(time_state_t), intent(in) :: time
    ! Deallocate CSV arrays
    if (allocated(csv_s)) deallocate(csv_s)
    if (allocated(csv_u)) deallocate(csv_u)
    if (allocated(csv_v)) deallocate(csv_v)
    if (allocated(csv_w)) deallocate(csv_w)


  end subroutine finalize

 
!=============================================================================!
  ! User-defined initialization called just before time loop starts
  subroutine initialize(time)
    type(time_state_t), intent(in) :: time

    integer :: nmode(trip_nline_max), ierr
    real(kind=rp), dimension(3,trip_nline_max) :: spos, epos, smth
    real(kind=rp) :: rota(trip_nline_max), tdt(trip_nline_max)
    logical :: lext(trip_nline_max)


    type(field_t), pointer :: u
    real(kind=rp) :: t
    integer :: ntot

    !
    ! Tripping
    !
    spos(1,1) = SPOSX01
    spos(2,1) = SPOSY01
    spos(3,1) = SPOSZ01
    epos(1,1)= EPOSX01
    epos(2,1)= EPOSY01
    epos(3,1)= EPOSZ01
    smth(1,1)= SMTHX01
    smth(2,1)= SMTHY01
    smth(3,1)= SMTHZ01
    rota(1) = ROTA01
    nmode(1) = NMODE01
    tdt(1) = TDT01
    lext(1) = LEXT01

    u => neko_registry%get_field("u")
    t = time%t

    ! initializes the tripping parameters
    ! this includes finding a map of the GLL points to the tripping line, etc.
    call tripper%init( u%dof , nline, nmode, tiamp, tdamp, &
                       spos, epos, smth, lext, rota, tdt, t)
    ! Read velocity profile from CSV file
    if (.not. csv_loaded) call read_velocity_profile_csv()

  end subroutine initialize

  !=============================================================================!
  ! Read velocity profile from CSV file
  subroutine read_velocity_profile_csv()
    character(len=256) :: filename
    integer :: unit_num, ios, i
    real(kind=rp) :: s_val, u_val, v_val, w_val

    filename = 'streamwise_slice_h24.csv'     ! Put here correct file name

    ! Allocate arrays
    allocate(csv_s(max_csv_points))
    allocate(csv_u(max_csv_points))
    allocate(csv_v(max_csv_points))
    allocate(csv_w(max_csv_points))

    ! Open CSV file
    open(newunit=unit_num, file=trim(filename), status='old', action='read', iostat=ios)
    if (ios /= 0) then
      write(*,*) 'Error: Could not open CSV file: ', trim(filename)
      csv_loaded = .false.
      return
    end if

    ! Skip header line
    read(unit_num, *, iostat=ios)

    ! Read data
    csv_npoints = 0
    do i = 1, max_csv_points
      read(unit_num, *, iostat=ios) s_val, u_val, v_val, w_val
      if (ios /= 0) exit
      csv_npoints = csv_npoints + 1
      csv_s(csv_npoints) = s_val
      csv_u(csv_npoints) = u_val
      csv_v(csv_npoints) = v_val
      csv_w(csv_npoints) = w_val
     ! write(*,*) 'Loaded arclength: ', csv_s(csv_npoints), ' Loaded velocity', csv_v(csv_npoints)
    end do

    close(unit_num)

    if (csv_npoints > 0) then
      csv_loaded = .true.
      !write(*,*) 'Loaded velocity profile: ', csv_npoints, ' points'
      !write(*,*) '  s range: ', csv_s(1), ' to ', csv_s(csv_npoints)
    else
      csv_loaded = .false.
      write(*,*) 'Error: No data points loaded from CSV'
    end if

  end subroutine read_velocity_profile_csv

!=============================================================================!
  ! Interpolate velocity from CSV data
  ! interpolation required since data points in csv file do not match the mesh points for the DNS
  function interpolate_velocity(s_val) result(uvw)
    real(kind=rp), intent(in) :: s_val
    real(kind=rp) :: uvw(3)
    real(kind=rp) :: s1, s2, u1, u2, v1, v2, w1, w2, alpha
    integer :: i
    
    uvw = 0.0_rp
    if (.not. csv_loaded .or. csv_npoints < 2) then
      return
    end if

    ! Handle out of bounds
    if (s_val <= csv_s(1)) then
      uvw(1) = csv_u(1)
      uvw(2) = csv_v(1)
      uvw(3) = csv_w(1)
      return
    end if

    if (s_val >= csv_s(csv_npoints)) then
      !write(*,*) 'third if'
      uvw(1) = csv_u(csv_npoints)
      uvw(2) = csv_v(csv_npoints)
      uvw(3) = csv_w(csv_npoints)
      return
    end if

    ! Find the interval and interpolate
    do i = 1, csv_npoints - 1
      if (s_val >= csv_s(i) .and. s_val <= csv_s(i+1)) then
        s1 = csv_s(i)
        s2 = csv_s(i+1)
        u1 = csv_u(i)
        u2 = csv_u(i+1)
        v1 = csv_v(i)
        v2 = csv_v(i+1)
        w1 = csv_w(i)
        w2 = csv_w(i+1)

        alpha = (s_val - s1) / (s2 - s1)
        uvw(1) = u1 + alpha * (u2 - u1)
        uvw(2) = v1 + alpha * (v2 - v1)
        uvw(3) = w1 + alpha * (w2 - w1)
        !write(*,*) 'Interpolated velocity:', uvw(2)
        exit
      end if
    end do

  end function interpolate_velocity

!=============================================================================!
  ! Blending from plane section to curved section and from curved section to straight tail
  ! C2-continuous ramp used to blend the top-wall regions:
  !   0 for t<=0, 1 for t>=1, smooth (zero 1st & 2nd derivative) at the ends.
  function smoothstep(t) result(s)
    real(kind=rp), intent(in) :: t
    real(kind=rp) :: s, tc
    tc = max(0.0_rp, min(1.0_rp, t))
    s  = tc*tc*tc*(tc*(tc*6.0_rp - 15.0_rp) + 10.0_rp)
  end function smoothstep

!=============================================================================!

!=============================================================================!
   subroutine userf(scheme_name, rhs, time)
     character(len=*), intent(in) :: scheme_name
     type(field_list_t), intent(inout) :: rhs
     type(time_state_t), intent(in) :: time

     type(field_t), pointer :: rhs_u, rhs_v, rhs_w
     real(kind=rp) :: y
     integer :: ix, iy, iz, iel
     real(kind=rp) :: ffx,ffy,ffz

     if (scheme_name .eq. 'fluid') then

       rhs_u => rhs%get_by_index(1)
       rhs_v => rhs%get_by_index(2)
       rhs_w => rhs%get_by_index(3)

       call field_rzero(rhs_u,tripper%dof%size())
       call field_rzero(rhs_v,tripper%dof%size())
       call field_rzero(rhs_w,tripper%dof%size())


      
       if (NEKO_BCKND_DEVICE .eq. 1) then
           ! tripper%apply_device uses c pointers
           call tripper%apply_device(rhs_u%x_d, rhs_v%x_d, rhs_w%x_d)
       else
          ! tripline_org only sets the temp values to zero and calls tripper%apply
          ! tripper%apply uses arrays
          do iel = 1, tripper%msh%nelv
             do iz = 1, tripper%Xh%lz
                do iy = 1, tripper%Xh%ly
                   do ix = 1, tripper%Xh%lx
                      call tripline_org(ffx,ffy,ffz,ix,iy,iz,iel)
                      rhs_u%x(ix,iy,iz,iel) = ffx
                      rhs_v%x(ix,iy,iz,iel) = ffy
                      rhs_w%x(ix,iy,iz,iel) = ffz
                   end do
                end do
             end do
          end do
       end if

     end if
 
   end subroutine userf

!=============================================================================!
   !> Tripline forcing
   ! subroutine that only sets the values to zero and calls tripper%apply
   subroutine tripline_org(u, v, w, j, k, l, e )
     real(kind=rp), intent(inout) :: u
     real(kind=rp), intent(inout) :: v
     real(kind=rp), intent(inout) :: w
     integer, intent(in) :: j
     integer, intent(in) :: k
     integer, intent(in) :: l
     integer, intent(in) :: e

     u = 0.0_rp
     v = 0.0_rp
     w = 0.0_rp

     call tripper%apply(u,v,w,j,k,l,e)

   end subroutine tripline_org


!=============================================================================!
! this makes a "fake" sine-shaped profile for the inflow as a proxy for the Blasius profile
! note that the same can done using the built-in Blasius inflow in the code, i.e., blasius_profile as boundary condition
   subroutine user_dirichlet_conditions(fields, bc, time)
    type(field_list_t), intent(inout) :: fields
    type(field_dirichlet_t), intent(in) :: bc
    type(time_state_t), intent(in) :: time

    type(dofmap_t ), pointer :: dof
    type(field_t), pointer :: u, v, w
    real(kind=rp) :: x, y, z, tx, ty, norm, nx, ny, plane_limit, st ,ct, s, r, test_lim
    real(kind=rp) :: alpha, theta
    integer :: i, msk_ind, msk_ind_last, msk_ind_next

    real(kind=rp) ::  fluid_nu,dist,th, yy
    real(kind=rp) ::  Uinf,delta99
    real(kind=rp) :: tol, uvw(3)
    integer :: unit_db, rank
    integer :: ierr
    character(len=32) :: filename
    real(kind=rp) :: rho, theta_min, theta_max
    integer :: n_curved
    ! Smooth blending of the top-wall regions
    real(kind=rp) :: sB, wA, wB, L_blend, s_csv_start
    real(kind=rp) :: v_flat(3), v_curve(3), v_tail(3)

    ! Only do this at the first time step since our BCs are constants.
    if (time%tstep .ne. 1) return

    ! Grab the dofmap from the first field in the list.
    dof => fields%dof(1)

    ! We only have the velocity solver here, so we know the contents of the
    ! field list, i.e. that it holds u, v, w.
    u => fields%get("u")
    v => fields%get("v")
    w => fields%get("w")

    Uinf = 1.0_rp
    r = 610.0_rp          ! change radius here
    alpha = PI / 6.0_rp   ! total arc angle (30 deg); tail starts where theta > alpha, change if angle changes



    ! Get MPI rank to avoid file collisions
    !call nekolib_mpi_rank(rank) 
    !call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
    !write(filename, '("debug_rank_", I0, ".csv")') rank
    
    !open(newunit=unit_db, file=trim(filename), status='replace', action='write')
    !write(unit_db, *) "x, y, st, ct, u, v" ! Header

    n_curved  = 0
    theta_min = huge(1.0_rp)
    theta_max = -huge(1.0_rp)

    do i = 1, bc%msk(0)
      msk_ind = bc%msk(i)
      msk_ind_last = bc%msk(i-1)
      msk_ind_next = bc%msk(i+1)

      x = dof%x(msk_ind, 1, 1, 1)
      y = dof%y(msk_ind, 1, 1, 1)
      z = dof%z(msk_ind, 1, 1, 1)

      


      tol = 1e-5_rp
      plane_limit = 325.0_rp      ! x-coordinate where plane section ends, adopt if geometry is changed
      ! inflow at x = 0
      if (x.lt.tol) then
        s = x
        u%x(msk_ind,1,1,1) = Uinf
        v%x(msk_ind,1,1,1) = 0.0_rp
        w%x(msk_ind,1,1,1) = 0.0_rp
        if (y.lt.1.0_rp) then
          u%x(msk_ind,1,1,1) = sin(y*PI/2)
        end if
      
      else
        ! --- Top wall: one continuous arclength coordinate, with the three
        ! regions (flat inlet / curved arc / straight tail) smoothly blended so
        ! there are no jumps at the seams.
        !
        ! theta is built from BOTH x and y (atan2), so it is the true angular
        ! position of the point about the arc centre (plane_limit, -r) at ANY
        ! wall-normal distance.  s = plane_limit + r*theta is then a single,
        ! continuous, monotone streamwise coordinate valid in every region:
        !   s < 255        -> free stream (1,0,0), fading into the CSV at s=255
        !   255 <= s <= sB -> CSV profile (flat inlet + curved arc + straight tail,
        !                     i.e. the full CSV up to its last point at s=784)
        !   s > sB         -> tail        (analytic free stream rotated by alpha)
        theta = atan2(x - plane_limit, y + r)
        s     = plane_limit + r * theta

        ! Seams (in s) and the length of each blend ramp.
        ! L_blend is in the same units as s; widen it for a gentler transition.
        ! The end seam sits where the CSV DATA ends (its last point), NOT at the
        ! geometric arc end: the CSV also covers the straight tail, so anchoring
        ! at csv_s(csv_npoints) keeps that data instead of discarding it.
        s_csv_start = csv_s(1)             ! first point in the CSV (s = 255)
        sB          = csv_s(csv_npoints)   ! last point in the CSV (s = 784): CSV -> tail
        L_blend     = 10.0_rp

        ! Region velocities:
        !  - flat : free stream (1, 0, 0), used BEFORE the CSV data starts
        !  - csv  : the CSV profile across its full extent (flat inlet + curved
        !           arc + straight tail), clamped to its last value beyond the data
        !  - tail : free stream rotated by alpha (streamwise = cos a, -sin a)
        v_flat  = [ Uinf,        0.0_rp,      0.0_rp ]
        v_curve = interpolate_velocity(s)
        v_tail  = [ cos(alpha), -sin(alpha),  0.0_rp ]

        ! Cross-fade weights:
        !   wA: 0 at s = s_csv_start - L_blend  ->  1 at s = s_csv_start
        !       (free stream fades INTO the CSV right where the CSV begins)
        !   wB: 0 at s = sB                     ->  1 at s = sB + L_blend
        !       (CSV fades into the analytic tail right where the CSV data ends)
        wA = smoothstep( (s - (s_csv_start - L_blend)) / L_blend )
        wB = smoothstep( (s - sB)                      / L_blend )

        ! Blend flat -> csv, then that result -> tail.
        uvw = (1.0_rp - wA)*v_flat + wA*v_curve
        uvw = (1.0_rp - wB)*uvw    + wB*v_tail

        u%x(msk_ind,1,1,1) = uvw(1)
        v%x(msk_ind,1,1,1) = uvw(2)
        w%x(msk_ind,1,1,1) = uvw(3)

        ! Diagnostics over the curved-arc range only.
        if (theta .ge. 0.0_rp .and. theta .le. alpha) then
          theta_min = min(theta_min, theta)
          theta_max = max(theta_max, theta)
          n_curved  = n_curved + 1
        end if
      endif

      ! Log the values for the first few steps or specific points
      !write(unit_db, '(6(F12.6, ","))') x, y, st, ct, u%x(msk_ind,1,1,1), v%x(msk_ind,1,1,1)
  
    enddo

    !write(*,*) 'user_dirichlet_conditions: curved-arc theta range [rad]: ', &
     !           theta_min, ' to ', theta_max, ' (alpha = ', alpha, &
    !            ', curved BC points: ', n_curved, ')'

    if (NEKO_BCKND_DEVICE .eq. 1) then
       call u%copy_from(HOST_TO_DEVICE, sync = .false.)
       call v%copy_from(HOST_TO_DEVICE, sync = .false.)
       call w%copy_from(HOST_TO_DEVICE, sync = .false.)
    end if

   end subroutine user_dirichlet_conditions

!=============================================================================!
! This is an extension of the sine-shaped profile inside the domain
  ! User-defined initial condition
  subroutine initial_conditions(scheme_name, fields)
    character(len=*), intent(in) :: scheme_name
    type(field_list_t), intent(inout) :: fields
    real(kind=rp) :: fluid_nu, dist, delta99, s, Uinf
    real(kind=rp) :: x, y, z, y_wall, st, ct, y_dist
    type(dofmap_t), pointer :: dof
    type (field_t), pointer :: u, v, w
    real(kind=rp), parameter :: R = 610.0_rp
    real(kind=rp), parameter :: x_start = 325.0_rp

    integer :: i, ntot 
    real(kind=rp) :: uvw(3)
    call read_velocity_profile_csv()
    dof => fields%dof(1)
    u => fields%get_by_name("u")
    v => fields%get_by_name("v")
    w => fields%get_by_name("w")

    fluid_nu = 0.00070_rp
    Uinf = 1.0_rp

    ! 1. Boundary Layer Thickness Growth
    ! We use the total distance from the leading edge (x + virtual offset)
    !dist = (1.0_rp / 5.29_rp)**2 * Uinf / fluid_nu
    !delta99 = 5.29_rp * sqrt(fluid_nu * (x + dist) / Uinf)


    ntot = dof%size()
    do i = 1, ntot
       x = u%dof%x(i,1,1,1)
       y = u%dof%y(i,1,1,1)
       z = u%dof%z(i,1,1,1)

       uvw = blasius_ic(u%dof%x(i,1,1,1),u%dof%y(i,1,1,1),u%dof%z(i,1,1,1))
       u%x(i,1,1,1) = uvw(1)
       v%x(i,1,1,1) = uvw(2)
       w%x(i,1,1,1) = uvw(3)
       !write(*,*) 'Applied initial u', u%x(i,1,1,1)
       !write(*,*) 'Applied initial v', v%x(i,1,1,1)
       !write(*,*) 'Applied initial w',w%x(i,1,1,1)
    end do

  end subroutine initial_conditions

!=============================================================================!
  ! application of a sine-shaped profile as an approximation for the Blasius profile


  function blasius_ic(x, y, z) result(uvw)
    real(kind=rp) :: x, y, z
    real(kind=rp) :: uvw(3)
    real(kind=rp) :: fluid_nu, dist, delta99
    real(kind=rp) :: Uinf, y_wall, y_dist, st, ct, u_mag, s
    real(kind=rp) :: x_end, y_wall_end, s_arc_end, ds, theta
    real(kind=rp) :: wA, s_csv_start, L_blend
    real(kind=rp) :: v_flat(3), v_csv(3)
    logical :: in_curved
    real(kind=rp), parameter :: R = 610.0_rp
    real(kind=rp), parameter :: x_start = 325.0_rp
    real(kind=rp), parameter :: alpha = PI / 6.0_rp ! 30 deg arc, matches user_dirichlet_conditions

    fluid_nu = 0.00070_rp
    Uinf = 1.0_rp

    ! 1. Boundary Layer Thickness Growth
    ! We use the total distance from the leading edge (x + virtual offset)
    dist = (1.0_rp / 5.29_rp)**2 * Uinf / fluid_nu
    delta99 = 5.29_rp * sqrt(fluid_nu * (x + dist) / Uinf)

    ! Geometry of the arc exit / start of the straight tail appended
    ! tangentially after the curved part (same construction as in
    ! user_dirichlet_conditions).
    x_end = x_start + R * sin(alpha)
    y_wall_end = R * (cos(alpha) - 1.0_rp)
    s_arc_end = x_start + R * alpha

    ! Angular position of the point about the arc centre (x_start, -R), built
    ! from BOTH x and y so it is correct at any wall-normal distance (interior
    ! field points sit at radius between R and R+h, not exactly on the wall R).
    ! The wall arclength is then s = x_start + R*theta, matching the corrected
    ! top-wall BC and the CSV.  theta also selects the branch below: theta < 0
    ! -> flat inlet, 0 <= theta < alpha -> curve, theta >= alpha -> straight tail.
    theta = atan2(x - x_start, y + R)
    s = x_start + R * theta

    ! plane scetion
    if (s .lt. x_start) then
      y_wall = 0.0_rp
      st = 0.0_rp
      ct = 1.0_rp
      s = x
      in_curved = .false.
    
    ! curved section
    else if (s .lt. s_arc_end) then
      ! s (and theta) computed above already hold the exact arclength /
      ! rotation angle, since the clamp above is inactive in this branch.
      st = sin(theta)
      ct = cos(theta)
      ! Calculate the vertical position of the wall at this x
      ! For a circle tangent to y=0 at x=325: y_wall = R - R*cos(theta)
      y_wall = R * (ct - 1.0_rp)
      in_curved = .true.
    
    ! straight tail
    else
      ! Wall continues tangentially from the arc exit, rotated by alpha,
      ! mirroring the straight-tail branch in user_dirichlet_conditions.
      st = sin(alpha)
      ct = cos(alpha)
      ds = (x - x_end) / ct
      y_wall = y_wall_end - ds * st
      s = s_arc_end + ds
      in_curved = .false.
    endif

    ! 2. Calculate distance from the wall
    y_dist = y - y_wall

    ! 3. Calculate Velocity Magnitude (Sine profile approximation)
    if (y_dist .le. 0.0_rp) then
      u_mag = 0.0_rp  ! Inside or on the wall
    else if (y_dist .lt. delta99) then
      u_mag = Uinf * sin((y_dist / delta99) * (PI / 2.0_rp))
    else
      u_mag = Uinf
    endif

    ! 4. Project magnitude into u, v, w. Above the boundary layer the free
    ! stream is taken from the CSV profile instead of the local tangent
    ! direction, so the IC matches the top-wall Dirichlet BC in
    ! user_dirichlet_conditions (which uses the same s here) and avoids a
    ! velocity jump at the top boundary on the first step. This covers the
    ! flat inlet AND the curved arc (s < s_arc_end); the straight tail keeps
    ! the analytic direction. The CSV only starts at s = s_csv_start (=255),
    ! so before that we keep (1,0,0) and blend smoothly INTO the CSV right
    ! where the data begins, matching the wA start-blend in the top-wall BC.
    if (y_dist .ge. delta99 .and. s .lt. s_arc_end) then
      s_csv_start = csv_s(1)             ! first point in the CSV (s = 255)
      L_blend     = 10.0_rp              ! matches the top-wall BC blend width
      wA          = smoothstep( (s - (s_csv_start - L_blend)) / L_blend )
      v_flat      = [ Uinf, 0.0_rp, 0.0_rp ]
      v_csv       = interpolate_velocity(s)
      uvw         = (1.0_rp - wA)*v_flat + wA*v_csv
    else
      uvw(1) = u_mag * ct
      uvw(2) = -u_mag * st
      uvw(3) = 0.0_rp
    endif

  end function blasius_ic

!=============================================================================!
  ! User-defined routine called at the end of every time step
  subroutine compute(time)
    type(time_state_t), intent(in) :: time

    ! updates the time dependent value of the trip
    ! IMPORTANT: if you restart from a field file (instead of checkpoint), 
    !            you will need to use the correct time here for tripping.
    call tripper%update( time%t )

  end subroutine compute
!=============================================================================!

end module user
