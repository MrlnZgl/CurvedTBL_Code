Description how to transform from a '.msh' file into a '.nmsh' file on the cluster

2D Gmsh Transformation:

1. upload .msh file on cluster
2. load intelmpi and intel
3. command: '~/neko/contrib/gmsh2nek/gmsh2nek' -> creates .re2 file
4. copy random .rea file in same folder
5. load openmpi and gcc
6. command: '~/Nek5000-19.0/bin/re2torea' -> creates out.rea
7. command: '~/Nek5000-19.0/bin/n2to3' with the following inputs: 

ASCII: 0
Number of levels = element number
Input gain: uniform =1
CEM: no
Boundary condition: P
 
8. command: '~/Nek5000-19.0/bin/reatore2' -> creates 3D_out.re2
9. load intelmpi and intel
10. command: 'srun -n 1 ~/neko/contrib/rea2nbin/rea2nbin 3D_out.re2' —> creates 3D_out.nmsh

