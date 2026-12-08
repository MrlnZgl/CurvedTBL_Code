# CurvedTBL_Code
This is a repo with all codes I used for my master thesis about DNS of curved TBL with zero-pressure gradient conditions. 


Workflow: 
1. Mesh generation with gmsh
2. run neko simulation with base configuration (Dirichlet BC with (1,0,0) velocity profile)
3. extract nu, omega and XX at certain streamwise position and store them as .dat-files
    - OF_interpolation_pp_script.py
    - TBL_pp_function.py
4. set up openfaom simulation with extracted quantities as inflow condition
    - Settings are all done inside BO_GP_spline_p10
    - In this case 10 probes at the top wall are used
    - In the beginning less points should be used (faster results for fast limitation of probe positions)
    - In 'yTopParams.in' mesh and geometry parameters are defined -> are then used in 'blockMeshDict'
5. run openfoam optimisation
6. extract velocity slice
    - extract_streamwise_slice.py
7. run neko simulation with optimised configuration
8. postprocess statistics



Files:

Mesh generation: 
- mesh_generation:
    - 'R100_deg30_struct.geo'
    - 'R100_deg90_unstruct.geo'
    - 'gmsh_transform_notes.md'

Neko simulation in REFERENCE configuration:
- neko_simulations:
    - reference_config:
        - R100_deg30_reference:
            - 'TBL_ZPG.case'
            - 'TBL_ZPG_reference.f90'
            - 'trip.f90'
            - 'slurm_chain.sh'
            - 'chain_restart_field.sh'

Extraction of inflow condition for OpenFOAM simulation:
- postprocessing
    - openfoam
        - 'OF_interpolation_script.py'
        - 'TBL_pp_functions.py'

Bayesian optimisation with OpenFOAM simulation:
- BO_GP_spline_p10

Extraction of velocity slice at constant wall-normal height from OpenFOAM simulation:
- openFoam_optimisation
    - 'extract_streamwise_slice.py'

Neko simulation in OPTIMISED configuration:
- neko_simulations:
    - optimised_config:
        - R100_deg30_optimised:
            - 'TBL_ZPG.case'
            - 'TBL_ZPG_optimised.f90'
            - 'trip.f90'
            - 'slurm_chain.sh'
            - 'chain_restart_field.sh'
            - 'streamwise_slice_h24.csv'

Postprocessing and plotting:
- postprocessing
    - neko
        - 'TBL_pp_script_cfg.py'
        - 'config_R100_deg90.py'
        - 'TBL_pp_function_sorted.py'
        - 'TBL_turbtrans_rebuild.py'
        - 'TBL_pp_plots.py'
        - 'plot_style.py'
        - 'TBL_plots_txt_Re.py'
        - 'TBL_plots_txt_s.py'
