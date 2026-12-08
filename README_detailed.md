# CurvedTBL_Code — Detailed Research Workflow

This repository contains the complete workflow used in the master's-thesis work on direct numerical simulations (DNS) of a turbulent boundary layer (TBL) over a curved wall with nominally zero-pressure-gradient (ZPG) conditions.

The work is structured as a coupled CFD chain:

1. Create a Neko DNS mesh.
2. Run a **reference** Neko simulation with a prescribed ZPG-like boundary condition.
3. Extract turbulence quantities and velocity profiles from the DNS inflow plane.
4. Use those profiles as inflow data for a lower-cost OpenFOAM RANS calculation.
5. Optimize the upper wall shape of the OpenFOAM domain with Bayesian optimization and Gaussian processes (BO-GP).
6. Extract a velocity slice from the optimized OpenFOAM solution.
7. Run Neko again with the optimized inflow configuration.
8. Post-process, interpolate, calculate budgets, and generate plots.

> **Terminology:** the repository mixes British and US spellings (`optimised`/`optimized`) and shortened names (`Neko`/`neko`, `OpenFOAM`/`openFoam`, `Openfoam`). They refer to the same cases and software components.

---

## 1. Scientific objective

The setup simulates a flat-plate inflow followed by a circular-arc bend and, for the post-bend section, a recovery/tail region.

The lower wall follows:

- a straight inlet,
- a circular arc with radius \(R=610\),
- and a tangential straight tail.

The optimizer changes the height of a spline-shaped upper wall. The control values are denoted `theta2`–`theta11` in the 10-parameter OpenFOAM setup. They represent wall-normal top-wall heights above the curved bottom wall; `theta = Ly` represents the neutral, approximately ZPG cross-section.

The objective is to minimize the Clauser pressure-gradient parameter

\[
\beta = \frac{\delta^*}{\tau_w/\rho}\frac{dp_e}{dx}
\]

relative to a target value, which is `beta_target_val = 0.0` in the current 10-point configuration. Thus, the target objective is zero pressure gradient over the scored domain region.

The OpenFOAM objective is a weighted RMS:

\[
\mathcal{R} = \sqrt{
\frac{\sum_i w_i(\beta_i-\beta_{target,i})^2}{\sum_i w_i}
}
\]

The current configuration strongly weights stations from the inlet through the straight-to-curved transition, because this is where the pressure-gradient spike is most sensitive to the upper-wall shape.

---

## 2. Repository structure

```text
CurvedTBL_Code/
├── README.md                         # Short overview
├── READMECopilot.md                  # This detailed documentation
├── preprocessing/
│   ├── mesh_generation/              # Gmsh geometry and Neko mesh conversion notes
│   └── openFoam_optimisation/
│       ├── extract_streamwise_slice.py
│       └── BO_GP_spline_p10/         # Main 10-D OpenFOAM optimization setup
├── neko_simulations/
│   ├── reference_config/             # Reference Neko runs
│   └── optimised_config/             # Optimized/inflow-forced Neko runs
└── postprocessing/
    ├── openfoam/                     # Extract DNS profiles for OpenFOAM inflow
    └── neko/                         # Interpolation, averaging, budgets, and plots
```

### Main implementation directories

- `preprocessing/mesh_generation/`
  - Gmsh `.geo` definitions for 30° structured and 90° unstructured meshes.
  - Notes for converting Gmsh `.msh` files to Neko `.nmsh` files.
- `preprocessing/openFoam_optimisation/BO_GP_spline_p10/`
  - Main BO-GP driver.
  - OpenFOAM case generation and post-processing.
  - GP surrogate, warm-start logic, and SLURM scripts.
- `preprocessing/openFoam_optimisation/extract_streamwise_slice.py`
  - Extracts an OpenFOAM velocity profile at a chosen wall-normal height.
- `neko_simulations/reference_config/`
  - Neko case files and restart chaining for the reference DNS.
- `neko_simulations/optimised_config/`
  - Neko case files and restart chaining for the optimized configuration.
  - Includes an example optimized velocity slice CSV.
- `postprocessing/openfoam/`
  - Converts Neko statistics into OpenFOAM-compatible inflow fields.
- `postprocessing/neko/`
  - Time averaging, interpolation, budget reconstruction, and plotting.

---

## 3. End-to-end workflow

### Stage A — Build the Neko mesh

Use the Gmsh scripts in `preprocessing/mesh_generation/`:

- `R100_deg30_struct.geo`: structured 30° curved-domain example.
- `R100_deg90_unstruct.geo`: 90° curved-domain mesh example.

The scripts are geometry sources, not standalone cluster launch scripts. Before generating a mesh:

1. Adjust the radius, angle, wall height, and element counts.
2. Generate `.msh` from Gmsh.
3. Follow `gmsh_transform_notes.md` to convert the mesh through the Gmsh-to-Nek, re2torea, n2to3, and rea2nbin tools.
4. Produce the final `.nmsh` file required by Neko.

Element counts and polynomial order must be selected together. The comments in the geometry files explicitly warn that changing the domain size or bend requires updating element numbers to maintain near-wall resolution and the intended y-plus scaling.

### Stage B — Run the reference Neko simulation

Files: `neko_simulations/reference_config/R100_deg30_reference/`

- `TBL_ZPG.case`: Neko case description.
- `TBL_ZPG_reference.f90`: reference user routines and boundary conditions.
- `trip.f90`: tripping-force implementation.
- `slurm_chain.sh`: submits the Neko job and invokes restart handling.
- `chain_restart_field.sh`: chains restart directories from the latest field file.

The reference `.case` shows the present physical/numerical settings:

- density \(\rho=1\),
- kinematic viscosity \(\nu=0.00070\),
- variable timestep with target CFL 0.5,
- third-order time integration,
- seventh-order polynomial discretization,
- PnPn fluid scheme,
- full-fluid statistics beginning at the configured start time.

The `slurm_chain.sh` script is configured for 360 MPI ranks (`5 × 72`). Adapt the number of nodes/ranks to the target cluster.

The restart script:

- reads the Neko `.f00000`-style field files,
- chooses the field with the greatest simulation time,
- creates a separate restart directory,
- advances or raises the polynomial/time-order setting according to the built-in ladder,
- resubmits until the final time or restart limit is reached.

Use `STOP_CHAIN` in the chain root to stop automated resubmission.

### Stage C — Extract reference profiles for OpenFOAM

Primary script: `postprocessing/openfoam/OF_interpolation_script.py`

This script:

- reads Neko/Postprocessing statistics,
- converts 2D statistics to 3D fields,
- creates an interpolation plane at a streamwise location,
- extracts velocity, Reynolds stresses, and budget fields,
- computes boundary-layer friction quantities,
- writes interpolation/profile data usable as OpenFOAM inflow conditions.

The script relies heavily on case-specific absolute paths and the PySEMTools ecosystem. Before running it, update:

- `top_dir` to the reference Neko data location,
- `CASE` to the OpenFOAM mesh/case,
- `stats_dir` and output filenames,
- `x_Retheta_offset` or the desired streamwise extraction position,
- the expected DNS wall-height cutoff,
- `Reynolds_number = 1 / nu`.

The helper module `postprocessing/openfoam/TBL_pp_functions.py` contains boundary-layer and interpolation calculations used in this stage.

### Stage D — Configure and run the BO-GP optimization

Primary settings: `preprocessing/openFoam_optimisation/BO_GP_spline_p10/params.py`

Important setting groups are:

- iteration range: `iStart`, `iEnd`,
- domain geometry: `plane_length`, `R_wall`, `alpha`, `tail_length`,
- mesh resolution: `Nx`, `Ny`, `Nz`, `Ny_bot`, `Ny_top`,
- objective exclusions: `in_exc`, `out_exc`,
- objective weighting: `obj_w_emph`, `obj_w_x_lo`, `obj_w_x_hi`,
- 10 spline locations: `LX_CP`,
- admissible parameter ranges: `qBound`,
- GP settings: `sigma_d`, `kernelType`, `nGPinit`, tolerances,
- runtime: `tEnd`, `nProcessors`.

The current 10-D configuration has:

- 70 length units of straight inlet,
- a 30°/`π/6` circular bend,
- radius 610,
- a 140-length-unit tail,
- 72 MPI ranks,
- 600 pseudo-time iterations,
- and Matérn 5/2 GP kernel settings.

`LX_CP` contains two straight/onset control points and eight curved-arc control points. `OFpre/main_pre.py` writes the corresponding OpenFOAM `splineX*` and `splineY*` values to `OFcase/system/yTopParams.in`.

#### Warm start

Run:

```bash
sbatch submit_warmstart_tail.sh
```

This executes `warmstart_tail.py`, which:

1. reads the best distinct samples from a previous 8-D p8 GP list,
2. pads the new onset/straight parameters to the neutral height `Ly`,
3. re-evaluates the designs on the 10-D/tail mesh,
4. writes a fresh `gpOptim/workDir/gpList.dat`,
5. stores acceptable CFD results under `storage/current/`.

After warm-starting, update `iStart` and `nGPinit` in `params.py` according to the number of samples written.

#### Full optimization

Submit with:

```bash
sbatch submit_BOGP.sh
```

`driver_BOGP.py` performs one complete iteration:

1. asks `gpOpt_TBL.py` for the next GP point,
2. writes the spline geometry,
3. cleans and regenerates the OpenFOAM mesh,
4. decomposes and runs `simpleFoam`,
5. reconstructs the result,
6. calculates the objective,
7. backs up good runs,
8. updates the GP and convergence plots.

The OpenFOAM step also uses `OFrun.sh` to launch `simpleFoam -parallel` in the compute allocation.

Objective post-processing uses `OFpost/main_post.py` to:

- read cell centres and fields,
- calculate wall shear stress and pressure-gradient-derived quantities,
- compute `Re_theta`, `deltaStar`, `delta99`, and `beta`,
- apply the weighted RMS objective.

Diverged or extreme objective values above the configured cap are clamped to `2.0` before entering the GP list.

#### Main generated artifacts

During optimization, expected artifacts include:

- `gpOptim/workDir/gpList.dat`: parameter/objective history,
- `data/*.npy`: post-processing arrays when enabled,
- `figs/*.pdf`: convergence and flow-distribution plots,
- `OFcase/log`: solver output,
- `storage/current/<iteration>/`: selected good CFD snapshots,
- `driver.log`, `warmstart_tail.log`: run logs.

### Stage E — Extract an optimized streamwise slice

Script: `preprocessing/openFoam_optimisation/extract_streamwise_slice.py`

The script reads decomposed OpenFOAM cell centres and velocity fields directly, so `reconstructPar` is not required. It interpolates velocity onto a constant wall-normal slice in the straight and curved sections.

Output columns are:

```text
s, u, v, w
```

where `s` is wall arc-length and `u,v,w` are Cartesian velocity components.

Example:

```bash
python3 extract_streamwise_slice.py \
  --case /path/to/OFcase \
  --time 600 \
  --height 24.0 \
  --npts 1001 \
  --out streamwise_slice_h24.csv
```

The script has cluster-specific defaults for `CASE_DIR` and `PARAMS_DIR`; replace both with valid local or cluster paths before use.

The output CSV is intended to become the inflow velocity boundary condition for the optimized Neko simulation.

### Stage F — Run the optimized Neko simulation

Files: `neko_simulations/optimised_config/R100_deg30_optimized/`

- `TBL_ZPG.case`: optimized Neko case,
- `TBL_ZPG_optimised.f90`: optimized boundary-condition/user routines,
- `slurm_chain.sh` and `chain_restart_field.sh`: HPC job and restart control,
- `streamwise_slice_h24.csv`: example OpenFOAM velocity slice at wall-normal height 24.

The reference and optimized cases share the same Neko restart/chaining pattern. The important difference is the velocity boundary condition, with the optimized case consuming the extracted wall-space velocity profile rather than the reference ZPG profile.

As in the reference stage, the `.f90` routine includes geometry-sensitive coordinate transformations. When changing radius, angle, or tail orientation, inspect and update the angle/radius rotation and user-velocity implementation together with the mesh and `.case` file.

### Stage G — Post-process Neko statistics

The most configurable post-processing entry point is:

```bash
mpirun -n <ranks> python postprocessing/neko/TBL_pp_script_cfg.py \
  /path/to/config_R100_deg30.py
```

or:

```bash
TBL_CONFIG=/path/to/config_R100_deg30.py \
mpirun -n <ranks> python postprocessing/neko/TBL_pp_script_cfg.py
```

The configuration system is designed so case-specific paths and geometry are kept outside the pipeline. `config_R100_deg90.py` is an example. Copy it and adjust:

- `top_dir`, `neko_data`, `stats_dir`,
- viscosity and Reynolds number,
- bend start, radius, angle, and tail length,
- interpolation grid parameters,
- input/output filenames,
- pipeline switches,
- smoothing parameters,
- u-tau method,
- plot stations and budget components.

The pipeline is divided into eight logical stages:

0. optionally index and time-average raw statistics,
1. convert 2D to 3D statistics and create additional fields,
2. create a wall-following or curved-wall interpolation grid,
3. interpolate statistics onto that grid,
4. Gaussian smooth the resulting fields,
5. calculate Reynolds-stress budgets,
6. rotate tensors to a local curved-wall frame and calculate boundary-layer quantities,
7. create plots or export text profiles.

`TBL_turbtrans_rebuild.py` is an additional correction: it reconstructs turbulent transport directly from stored triple products on the structured interpolation grid, avoiding cancellation of large mean-flow terms. This is useful for curved-wall budget plots and is used instead of replacing only with raw PySEMTools turbulent-transport data.

The repository also contains faster direct plotting/text-export scripts:

- `TBL_pp_plots.py`: direct plotting from postprocessed HDF5 data.
- `TBL_plots_txt_Re.py`: profiles plotted against Reynolds number.
- `TBL_plots_txt_s.py`: profiles plotted against streamwise arc-length coordinate.
- `TBL_pp_script_cfg.py`: full configurable pipeline.
- `TBL_turbtrans_rebuild.py`: corrected turbulent-transport reconstruction.

---

## 4. Software requirements

The scripts indicate use of a cluster with separate environments for OpenFOAM and Neko.

### OpenFOAM optimization

The SLURM scripts load:

- GCC 11.5,
- OpenMPI 4.1.8,
- OpenFOAM 13,
- Python 3.13 Miniforge,
- a Conda environment named `venv_OF_opti`.

Typical Python requirements include:

- NumPy,
- SciPy,
- Matplotlib,
- GPy,
- GPyOpt,
- mpi4py, for components that use MPI.

### Neko

The reference SLURM script indicates:

- GCC 11.5,
- OpenMPI 4.1.3 or 4.1.8,
- MKL,
- Python 3.13 Miniforge,
- an externally sourced Neko environment/load script.

The exact Neko executable and mesh conversion tools must be available from the user's HPC software setup.

### Neko post-processing

The scripts require:

- NumPy,
- SciPy,
- h5py,
- mpi4py,
- Matplotlib,
- PyVista,
- fluidfoam,
- PySEMTools.

The repository does not currently contain a dependency manifest or lock file. Record and use a project-specific environment before attempting a full rerun.

---

## 5. Running the OpenFOAM optimization locally or on a cluster

The HPC scripts assume cluster-specific paths and module names. Portability steps are:

1. Copy the `BO_GP_spline_p10` directory to a local or cluster path.
2. Update module names and Conda environment paths in `submit_BOGP.sh` and `submit_warmstart_tail.sh`.
3. In `params.py`, update geometry and search bounds if needed.
4. Verify that `OFcase/` contains the OpenFOAM dictionaries and boundary files used by `blockMesh` and `simpleFoam`.
5. Warm-start or initialize `gpOptim/workDir/gpList.dat` consistently with `iStart`.
6. Submit the warm-start job, then set `iStart/nGPinit` and submit the optimization job.

For a first test, reduce:

- `iEnd`,
- `nProcessors` only if the mesh supports the decomposition,
- `tEnd`,
- or the number of GP dimensions/control points.

Do not change `LX_CP` without changing `qBound` and `nPar` consistently.

---

## 6. Data and file conventions

- `.case`: Neko configuration JSON-with-comments.
- `.f90`: Neko Fortran user routines.
- `.nmsh`: Neko mesh format.
- `.geo`: Gmsh geometry source.
- `.csv`: extracted OpenFOAM/Neko streamwise velocity slice.
- `.dat`: text data and GP sample lists.
- `.npy`: NumPy arrays for OpenFOAM post-processing.
- `.hdf5`: PySEMTools averaged statistics and Reynolds-stress budgets.
- `.pdf`: Matplotlib diagnostics and plots.
- `gpList.dat`: one row for each GP design and objective response.

Several scripts use hard-coded Lustre, `/scratch`, or `/home/hpc/...` paths. Treat these as examples tied to the original cluster and replace them before reproducing the run.

---

## 7. Known limitations and porting cautions

- Absolute HPC paths appear in multiple scripts and `.py/.sh` files.
- The repository has no automated end-to-end test or environment manifest.
- The OpenFOAM post-processing parser assumes a particular text layout in `transportProperties`, `C`, and field files.
- The current mesh geometry and objective settings are highly case-specific.
- The restart scripts depend on Neko field-header contents and the exact field filename pattern.
- Optimizer state is stored in text and copied field directories, so a restart must keep `gpList.dat`, `iStart`, and `nGPinit` synchronized.
- The post-processing scripts include literature data-discovery logic and may require their corresponding reference folders to build full plots.
- Directory names differ between `reference_config`/`optimised_config` and `optimized` spellings used in individual paths. Check exact on-disk capitalization and spelling.
- Most scripts are research-grade batch utilities rather than installable Python packages.

---

## 8. Reproducibility checklist

Before reproducing the complete workflow:

- [ ] record the machine and cluster module versions,
- [ ] save the exact Conda/Python environment,
- [ ] replace all absolute paths,
- [ ] confirm Neko mesh dimensions and polynomial order,
- [ ] confirm OpenFOAM radius, tail, and wall-height settings,
- [ ] confirm all `LX_CP` positions and `qBound` entries are synchronized,
- [ ] keep warm-start GP samples consistent with `iStart` and `nGPinit`,
- [ ] archive `gpList.dat`, `params.py`, `yTopParams.in`, and solver logs,
- [ ] retain the OpenFOAM case and final Neko `.case`/`.f90` pair,
- [ ] record the Neko extraction station and viscosity,
- [ ] copy the exact post-processing configuration next to exported results.

Following this checklist preserves the geometry, optimization state, and post-processing assumptions needed to reproduce a particular DNS or optimized-wall result.
