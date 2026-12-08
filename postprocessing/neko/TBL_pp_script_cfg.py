# Postprocessing script
# can directly call plot-script to build plots
# or store data in txt-file
# create plots from .txt.-file with TBL_plots_txt_Re.py and TBL_plots_txt_s.py
########################## postprocessing script ############################
# Post-processes Neko TBL statistics with PySEMTools.
# All case-specific parameters live in a separate config file.
#
#   mpirun -n <N> python TBL_pp_script_cfg.py config_R100_deg90.py
#   (or:  TBL_CONFIG=config_R100_deg90.py mpirun -n <N> python TBL_pp_script_cfg.py)
#
# Pipeline (steps switched on/off in the config):
#   0 index + time-average   1 2D->3D + pstats   2 points   3 interpolate
#   4 smooth                 5 budgets           6 rotate + BL quantities + plots
##############################################################################
import os
import sys
import json
import shutil
import importlib.util
import subprocess as sp

import numpy as np
import scipy as sc
import scipy.ndimage            # makes sure sc.ndimage exists
import h5py
from mpi4py import MPI

from pysemtools.postprocessing.statistics.RS_budgets import (
    compute_and_write_additional_pstat_fields,
    interpolate_all_stat_and_pstat_fields_onto_points,
    convert_2Dstats_to_3D,
)
from pysemtools.postprocessing.file_indexing import index_files_from_folder
from pysemtools.postprocessing.statistics.time_averaging import average_field_files
from pysemtools.postprocessing.statistics.RS_budgets_interpolatedPoints_notMPI import (
    read_interpolated_stat_hdf5_fields,
    calculate_budgets_in_Cartesian,
)
from pysemtools.postprocessing.statistics.tensor_manipulations import *   # rotate_* functions
from pysemtools.io.ppymech.neksuite import pynekread
from pysemtools.datatypes.msh import Mesh
from pysemtools.datatypes.field import FieldRegistry

from postprocessing.neko.TBL_pp_function_sorted import *
from TBL_pp_plots import *

comm = MPI.COMM_WORLD
rank = comm.Get_rank()


# =============================================================================
# CONFIG: load the file given on the command line (or via $TBL_CONFIG)
# =============================================================================
def load_config(path):
    """Import a python file as a module and return it."""
    path = os.path.abspath(path)
    if not os.path.isfile(path):
        sys.exit(f"config file not found: {path}")
    spec = importlib.util.spec_from_file_location("tbl_cfg", path)
    cfg = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cfg)
    cfg.__file__ = path
    return cfg


def check_config(cfg):
    """Fail early with a clear message instead of crashing halfway through a job."""
    errors = []
    if not os.path.isdir(cfg.top_dir):
        errors.append(f"top_dir does not exist: {cfg.top_dir}")
    if cfg.utau_method not in ("fit", "gradient"):
        errors.append(f"utau_method must be 'fit' or 'gradient', got {cfg.utau_method!r}")
    for flag in ("do_indexing_averaging", "create_pstats", "extract_fields",
                 "create_points_with_stretching", "do_interpolation", "do_averaging",
                 "calculate_budgets", "create_budget_plots", "save_txt_profiles",
                 "save_beta_dpds"):
        if not isinstance(getattr(cfg, flag), (bool, np.bool_)):
            errors.append(f"{flag} must be True/False")
    if (cfg.do_interpolation or cfg.do_averaging) and not cfg.create_points_with_stretching:
        errors.append("do_interpolation/do_averaging need create_points_with_stretching=True "
                      "(xyz and Nstruct are created there)")
    if errors:
        sys.exit("config errors:\n  " + "\n  ".join(errors))


cfg_path = sys.argv[1] if len(sys.argv) > 1 else os.environ.get("TBL_CONFIG")
if cfg_path is None:
    sys.exit("usage: python TBL_pp_script_cfg.py <config_file.py>   (or set $TBL_CONFIG)")
cfg = load_config(cfg_path)
check_config(cfg)

if rank == 0:
    os.makedirs(cfg.stats_dir, exist_ok=True)
    os.makedirs(cfg.plot_dir, exist_ok=True)
    # keep a copy of the config next to the results -> reproducible
    shutil.copy(cfg.__file__, os.path.join(cfg.stats_dir, "used_config.py"))
comm.Barrier()
os.chdir(cfg.stats_dir)


# =============================================================================
# HELPER FUNCTIONS
# =============================================================================
def build_consolidated_stats_index(comm, data_path, stats_file_types, stat_start_time,
                                   output_folder="./", out_name="fluid_stats_index.json"):
    """Connect stat files from different simulation runs into ONE index json."""
    index_files_from_folder(comm, folder_path=data_path, run_start_time=0,
                            stat_start_time=stat_start_time, output_folder=output_folder,
                            file_type=list(stats_file_types), include_file_contents=True,
                            include_time_interval=True, overwrite=True)
    out_path = os.path.join(output_folder, out_name)

    if comm.Get_rank() == 0:
        entries = []
        for ftype in stats_file_types:
            idx_name = os.path.join(output_folder,
                                    os.path.basename(ftype).split(".")[0] + "_index.json")
            if not os.path.exists(idx_name):   # skip series not present on disk
                continue
            with open(idx_name) as f:
                idx = json.load(f)
            series = sorted((v for v in idx.values()
                             if isinstance(v, dict) and "time" in v),
                            key=lambda e: e["time"])
            for j, e in enumerate(series):     # chain inside this series only
                prev = series[j - 1]["time"] if j > 0 else e["time"]
                e["time_previous_output"] = prev
                e["time_interval"] = e["time"] - prev
            entries += series

        entries.sort(key=lambda e: e["time"])
        consolidated = {"statistics_start_time": stat_start_time}
        for i, e in enumerate(entries):
            consolidated[i] = e
        total = sum(e["time_interval"] for e in entries)
        print(f"consolidated stats index: {len(entries)} files, "
              f"total averaging time = {total:.3f}")
        with open(out_path, "w") as f:
            json.dump(consolidated, f, indent=4)
    comm.Barrier()
    return out_path


def av_func(x):
    """Spatial smoothing for step 4 (gaussian, sigma in grid points, from the config)."""
    x = sc.ndimage.gaussian_filter1d(x, cfg.sigma_streamwise, axis=1)  # x
    x = sc.ndimage.gaussian_filter1d(x, cfg.sigma_wallnormal, axis=0)  # y (wall-normal)
    return x


# =============================================================================
# PIPELINE
# =============================================================================
fname_mesh = fname_mean = fname_stat = cfg.stats3D_filename

# ---- step 0: index + time-average raw stat files -------------------------------
if cfg.do_indexing_averaging:
    head = sp.run(f"head -c100 {os.path.join(cfg.top_dir, cfg.stats_header_file)}",
                  shell=True, capture_output=True, text=True).stdout.split()
    stats_start_time = float(head[cfg.stats_header_index])

    consolidated_index = build_consolidated_stats_index(
        comm, cfg.neko_data, cfg.stats_files, stats_start_time,
        output_folder="./", out_name=cfg.index_name)
    average_field_files(comm, field_index_name=consolidated_index, output_folder=cfg.stats_dir,
                        output_name=cfg.averaged_batch_name,
                        output_batch_t_len=cfg.avg_batch_t_len,
                        mesh_index="0", dtype=np.single, rel_tol=cfg.avg_rel_tol,
                        output_word_size=4, write_mesh=True)


# ---- optional: inspect a stats file (debug only) -----------------------------------
if cfg.extract_fields:
    msh = Mesh(comm, create_connectivity=False)
    fld = FieldRegistry(comm)
    pynekread(os.path.join(cfg.stats_dir, cfg.stats2D_filename), comm,
              msh=msh, fld=fld, data_dtype=np.single)
    for key in fld.fields.keys():
        print(f"{key} has {len(fld.fields[key])} fields")
    print("u shape", fld.fields["vel"][0].shape)


# ---- step 1: 2D stats -> 3D, additional pstat fields --------------------------------
if cfg.create_pstats:
    convert_2Dstats_to_3D(
        os.path.join(cfg.stats_dir, cfg.stats2D_filename),
        os.path.join(cfg.stats_dir, cfg.stats3D_filename),
        datatype="single")

    compute_and_write_additional_pstat_fields(
        cfg.stats_dir, fname_mesh, fname_mean, fname_stat,
        if_write_mesh=True,
        which_code=cfg.which_code,
        nek5000_stat_type=cfg.nek5000_stat_type,
        if_do_dssum_on_derivatives=cfg.if_do_dssum_on_derivatives)


# ---- step 2: interpolation points ----------------------------------------------------
# Geometry comes from cfg.points_params (same numbers as the bend markers cfg.s_arc).
# Must fit the mesh -> edit bend_radius / bend_angle_rad / tail_length etc. in the config.
if cfg.create_points_with_stretching:
    if rank == 0:
        xyz, Nstruct_from_function = curved_wall_interpolation_points(**cfg.points_params)
    else:
        xyz = 0


# ---- step 3: interpolate stats onto the points ---------------------------------------
if cfg.do_interpolation:
    interpolate_all_stat_and_pstat_fields_onto_points(
        cfg.stats_dir, fname_mesh, fname_mean, fname_stat, xyz,
        which_code=cfg.which_code,
        nek5000_stat_type=cfg.nek5000_stat_type,
        if_do_dssum_before_interp=cfg.if_do_dssum_before_interp,
        if_create_boundingBox_for_interp=cfg.if_create_boundingBox_for_interp,
        if_pass_points_to_rank0_only=cfg.if_pass_points_to_rank0_only,
        interpolation_output_fname=os.path.join(cfg.stats_dir, cfg.interpolated_fname),
        find_points_tol=cfg.find_points_tol)


# ---- step 4: structured reshape + smoothing -------------------------------------------
if cfg.do_averaging and rank == 0:
    read_interpolated_stat_hdf5_fields(
        cfg.stats_dir, cfg.Reynolds_number, cfg.If_average, cfg.If_convert_to_single,
        Nstruct_from_function, av_func, output_fname=cfg.fname_averaged)


# ---- step 5: Reynolds-stress budgets ---------------------------------------------------
if cfg.calculate_budgets and rank == 0:
    calculate_budgets_in_Cartesian(
        path_to_files=cfg.stats_dir,
        input_filename=cfg.fname_averaged,
        output_filename=cfg.fname_budget)


# ---- step 6: rotate, BL quantities, plots / export --------------------------------------
if cfg.create_budget_plots and rank == 0:

    # ---------- 6a. read budget file ----------
    with h5py.File(os.path.join(cfg.stats_dir, cfg.fname_budget), "r") as input_file:
        XYZ = np.array(input_file["XYZ"])

        v1, v2, v3 = define_vectors(XYZ)
        Q      = define_rotation_tensor_from_vectors(v1, v2, v3)
        Qtrans = np.transpose(Q, axes=(0, 1, 2, 4, 3))
        Nxyz   = XYZ.shape

        P      = np.array(input_file["P"])
        UVW    = np.array(input_file["UVW"])
        Rij    = np.array(input_file["Rij"])
        dUidXj = np.array(input_file["dUidXj"])

        Prod_ij       = np.array(input_file["Prod_ij"])
        Diss_ij       = np.array(input_file["Diss_ij"])
        PRS_ij        = np.array(input_file["PRS_ij"])
        Conv_ij       = np.array(input_file["Conv_ij"])
        PressTrans_ij = np.array(input_file["PressTrans_ij"])
        ViscDiff_ij   = np.array(input_file["ViscDiff_ij"])

        # turbulent transport rebuilt from the averaged file (instead of the wiggly stored one)
        from TBL_turbtrans_rebuild import rebuild_turbtrans
        TurbTrans_ij = rebuild_turbtrans(os.path.join(cfg.stats_dir, cfg.fname_averaged), XYZ)

        # ---------- 6b. rotate into wall-aligned frame ----------
        UVW_rot           = rotate_vector(UVW, Qtrans, Q)
        Rij_rot           = rotate_6c2D_tensor(Rij,           Qtrans, Q)
        Prod_ij_rot       = rotate_6c2D_tensor(Prod_ij,       Qtrans, Q)
        Diss_ij_rot       = rotate_6c2D_tensor(Diss_ij,       Qtrans, Q)
        PRS_ij_rot        = rotate_6c2D_tensor(PRS_ij,        Qtrans, Q)
        Conv_ij_rot       = rotate_6c2D_tensor(Conv_ij,       Qtrans, Q)
        PressTrans_ij_rot = rotate_6c2D_tensor(PressTrans_ij, Qtrans, Q)
        TurbTrans_ij_rot  = rotate_6c2D_tensor(TurbTrans_ij,  Qtrans, Q)
        ViscDiff_ij_rot   = rotate_6c2D_tensor(ViscDiff_ij,   Qtrans, Q)

        Res_ij = (Prod_ij_rot + Diss_ij_rot + PRS_ij_rot + PressTrans_ij_rot
                  + TurbTrans_ij_rot + ViscDiff_ij_rot + Conv_ij_rot)

        dUidXj     = np.reshape(dUidXj, (Nxyz[0], Nxyz[1], Nxyz[2], 3, 3), order="F")
        dUidXj_rot = rotate_2D_tensor(dUidXj, Qtrans, Q)

        Rer = np.float64(input_file["Rer_here"])
        print("Rer=", Rer)

    # ---------- 6c. boundary-layer quantities ----------
    x = XYZ[0, :, 0, 0]
    y = XYZ[:, 0, 0, 1]

    fluid_nu, tauW_over_rho, u_tau, delta_nu = calculate_friction_units(
        Rer, dUidXj_rot, y=y, UVW_rot=UVW_rot, method=cfg.utau_method)

    (delta99, delta99_approx, dStar, dStar_trunc,
     theta, theta_trunc, Uinf, H12) = calculate_TBL_quantities(x, y, UVW_rot[:, :, 0, :])

    Re_tau, Re_delta99, Re_dStar, Re_theta = calculate_reynolds_numbers(
        delta99, delta_nu, Uinf, fluid_nu, dStar, theta)

    # arc length along the wall
    y_wall = XYZ[0, :, 0, 1]
    ds = np.sqrt(np.diff(x) ** 2 + np.diff(y_wall) ** 2)
    s = np.zeros_like(x)
    s[1:] = np.cumsum(ds)

    # ---------- 6d. stations from target Re_theta ----------
    ix_plot = np.array([np.argmin(np.abs(Re_theta - rt)) for rt in cfg.plot_ReThetas],
                       dtype=np.int32)
    plot_spos     = s[ix_plot]
    plot_Re_theta = Re_theta[ix_plot]
    print("ix_plot          ", ix_plot)
    print("s at plots        ", plot_spos)
    print("Re_theta at plots ", plot_Re_theta)

    # ---------- 6e. optional txt exports ----------
    if cfg.save_txt_profiles:
        for ix in ix_plot:
            write_reference_style_profiles(
                os.path.join(cfg.export_dir, f"Re_{Re_theta[ix]:.0f}"), [ix], y,
                delta99, delta_nu, u_tau, Uinf,
                Re_theta, Re_tau, Re_dStar, H12, s,
                UVW_rot, Rij_rot,
                Prod_ij_rot, Conv_ij_rot, Diss_ij_rot,
                PRS_ij_rot, PressTrans_ij_rot, TurbTrans_ij_rot,
                ViscDiff_ij_rot, Res_ij)

    if cfg.save_beta_dpds:
        write_beta_dpds(cfg.export_dir, s, dStar, tauW_over_rho, P[0, :, 0, 0], Re_theta,
                        Uinf=Uinf, Re_tau=Re_tau, Re_dStar=Re_dStar, Re_delta99=Re_delta99,
                        delta99=delta99, theta=theta, H12=H12, u_tau=u_tau, delta_nu=delta_nu)

    # ---------- 6f. plots ----------
    os.chdir(cfg.plot_dir)
    s_arc = cfg.s_arc

    plot_tbl_thickness(x, delta99, delta99_approx, dStar, dStar_trunc, theta, theta_trunc)
    plot_reynolds_numbers(x, Re_dStar, Re_theta)
    plot_Ue_over_s(s, Uinf, s_anchor=s_arc[0], s_marks=s_arc)
    plot_near_wall_u(y, delta_nu, UVW_rot, u_tau, ix_plot, plot_spos, plot_Re_theta)
    plot_fluctuations(y, delta_nu, u_tau, Rij_rot, ix_plot, plot_spos, plot_Re_theta)
    plot_k_budgets(Nxyz, cfg.budget_names, ix_plot, y, delta_nu, u_tau,
                   Prod_ij_rot, Conv_ij_rot, Diss_ij_rot, PRS_ij_rot,
                   PressTrans_ij_rot, TurbTrans_ij_rot, ViscDiff_ij_rot, Res_ij,
                   plot_Re_theta)

    # ---- available but disabled plots (uncomment to use) ----
    # plot_u(y, delta99, UVW_rot, Uinf, ix_plot, plot_spos, plot_Re_theta)
    # plot_pressure_over_s(s, P[0, :, 0, 0], s_marks=s_arc)
    # plot_dpds_over_s(s, P[0, :, 0, 0], s_marks=s_arc)
    # plot_clauser(s, dStar, tauW_over_rho, P[0, :, 0, 0])
    # plot_delta_pressure_over_s(s, P[0, :, 0, 0], s_anchor=s_arc[0], s_marks=s_arc)
    # plot_accel_param_over_s(s, Uinf, fluid_nu, smooth_len=150.0, s_marks=s_arc)
    # plot_budgets(plot_spos, cfg.budget_names, ix_plot, y, delta_nu, u_tau,
    #              Prod_ij_rot, Conv_ij_rot, Diss_ij_rot, PRS_ij_rot, PressTrans_ij_rot,
    #              TurbTrans_ij_rot, ViscDiff_ij_rot, Res_ij, plot_Re_theta)
