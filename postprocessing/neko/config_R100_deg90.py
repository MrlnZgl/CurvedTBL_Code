"""
Case configuration for TBL_pp_script_cfg.py

Usage:  mpirun -n <N> python TBL_pp_script_cfg.py config_R100_deg90.py

Copy this file for a new case (e.g. config_R100_deg30.py) and edit the values.
Plain Python, so computed values like 1/0.0007 or np.deg2rad(30) are fine.
"""
import os
import numpy as np


# =============================================================================
# 1. CASE: paths
# =============================================================================
top_dir   = "/lustre/iwst/iwst128h/R100_deg90/reference/hsmg/restart13_poly7"
neko_data = top_dir                                  # folder with the raw Neko output
stats_dir = os.path.join(top_dir, "postprocess")     # all postprocessing output
plot_dir  = os.path.join(stats_dir, "plots")         # created automatically if missing
export_dir = os.path.join(stats_dir, "exported_profiles")


# =============================================================================
# 2. CASE: physics / geometry
# =============================================================================
which_code        = "neko"
nek5000_stat_type = ""                 # only relevant for Nek5000 stats
nu                = 0.0007             # kinematic viscosity
Reynolds_number   = 1 / nu

# ---- wall geometry: flat plate -> circular arc -> straight tail ----------------
# ONE source of truth: used for the interpolation points (step 2) AND the bend
# markers in the s-plots. (The old script had 30 deg in the plots but a 90 deg bend
# in user_defined_interpolating_points_highCurv -> they did not match.)
PI_GEO         = 3.142                 # value of pi used in the .geo / original code.
                                       # Set to np.pi if the mesh was built with exact pi.
bend_s_start   = 325.0                 # = plane_length: arc length where the bend starts
bend_radius    = 610.0
bend_angle_rad = PI_GEO / 2.0          # 90 deg
tail_length    = 162.5                 # straight part after the bend
s_arc = [bend_s_start,
         bend_s_start + bend_radius * bend_angle_rad]   # [start, end] of the bend

# ---- interpolation points (step 2), passed to curved_wall_interpolation_points ----
u_tau_ref = 0.0474954                  # reference u_tau -> sets the max wall-normal spacing
points_params = dict(
    plane_length = bend_s_start,
    radius       = bend_radius,
    alpha        = bend_angle_rad,
    tail_length  = tail_length,
    height       = 7.0 * 5,            # wall-normal mesh extent (delta_99 * 5)
    pol_order    = 7,                  # SEM polynomial order -> streamwise point density
    stretching   = 1.10,               # wall-normal growth factor
    nu           = nu,
    u_tau_ref    = u_tau_ref,
    # optional (defaults in the function): dr0=0.0007, drmax_factor=6.5,
    #   top_margin=0.5, out_margin=1.0, wall_lift=0.005
)

# Raw stats header: index of the stats start time in `head -c100 fluid_stats00.f00000`
stats_header_file  = "fluid_stats00.f00000"
stats_header_index = 7


# =============================================================================
# 3. FILE NAMES
# =============================================================================
stats2D_filename = "batches_fluid_stats00.f00000"     # 2D stats (input of step 1)
stats3D_filename = "batches_fluid_stats_3D0.f00000"   # 3D stats (output of step 1)
stats_files      = ["fluid_stats0.fld"]               # raw stat series for step 0
                                                      # (several for chained restarts)
index_name       = "fluid_stats_index.json"
averaged_batch_name = "batches_fluid_stats0"          # output name of time averaging

interpolated_fname = "interpolated_fields.hdf5"                         # step 3 out
fname_averaged     = "averaged_and_renamed_interpolated_fields.hdf5"    # step 4 out
fname_budget       = "pstat3d_format.hdf5"                              # step 5 out


# =============================================================================
# 4. SWITCHES (pipeline steps)
# =============================================================================
do_indexing_averaging         = False   # step 0
create_pstats                 = False   # step 1
extract_fields                = False   # debug: read stats file and print fields
create_points_with_stretching = True    # step 2
do_interpolation              = True    # step 3
do_averaging                  = True    # step 4
calculate_budgets             = True    # step 5
create_budget_plots           = True    # step 6
save_txt_profiles             = False   # Schlatter-style .txt profiles at the plot stations
save_beta_dpds                = False   # Clauser beta(s) / dP_e/ds(s) for the whole case


# =============================================================================
# 5. NUMERICS
# =============================================================================
# --- time averaging (step 0) ---
avg_batch_t_len = 50000
avg_rel_tol     = 0.05

# --- interpolation (steps 1-3) ---
if_do_dssum_on_derivatives       = False
if_do_dssum_before_interp        = False
if_create_boundingBox_for_interp = False   # useful if there is a cluster of points somewhere
if_pass_points_to_rank0_only     = True    # avoids duplicate points
find_points_tol                  = 1e-7

# --- spatial smoothing (step 4), sigma in GRID POINTS ---
If_average           = True      # False: reshape/rename only, no smoothing
If_convert_to_single = True
sigma_streamwise     = 7.0       # axis 1 (x)
sigma_wallnormal     = 1.5       # axis 0 (y)

# --- u_tau (step 6) ---
#   'fit'      : no-slip-enforced fit of U_s(n) over y+ < 2 (use for curved walls)
#   'gradient' : stored dUidXj at the first point off the wall (wrong in curved regions)
utau_method = "fit"

# --- stations for line plots / txt export (step 6) ---
plot_ReThetas = np.array([300, 700, 1000, 1200, 1300, 1400, 1500, 1600, 1700, 1800,
                          1900, 2000, 2100, 2200, 2300, 2400, 2500, 2600, 2700, 2800,
                          2900, 3000])
budget_names  = ["uu", "vv", "ww", "uv"]   # Reynolds-stress components in the budget plots
