
"""
Extract a streamwise slice at constant wall-normal height h from an OpenFOAM
simpleFoam result and write it to CSV in the DNS boundary-condition format:

    s, u, v, w

where s is arc-length along the domain, u/v/w are Cartesian Ux/Uy/Uz.

Geometry (read from params.py: plane_length, R_wall, Lx):
    Straight section: x in [0, plane_length], wall is at y=0
    Curved section:   arc centre (plane_length, -R_wall), angle alpha
    Arc-length:       s = x                        for x <= plane_length
                      s = plane_length + R_wall*theta  for the curved part,
                      where theta is the arc angle from the transition

Usage (activate conda env first):
    conda activate /home/hpc/iwst/iwst128h/.conda/envs/venv_BO_GP
    python3 extract_streamwise_slice.py [options]

Options:
    --case    PATH   Path to OFcase directory  (default: ./OFcase)
    --time    STR    Time directory to read    (default: 600)
    --height  FLOAT  Wall-normal height h      (default: 24.0)
    --npts    INT    Points along slice        (default: 1001)
    --out     PATH   Output CSV file           (default: streamwise_slice_h<h>.csv)

Requires numpy and scipy (available in venv_BO_GP).
Reads directly from decomposed processor directories — no reconstructPar needed.
"""

import argparse
import os
import re
import sys
import numpy as np
from scipy.interpolate import LinearNDInterpolator


# ===========================================================================
# USER CONFIGURATION — edit these values before running
# ===========================================================================

# Path to the OFcase directory (absolute or relative to this script)
CASE_DIR  = '/lustre/iwst/iwst128h/Openfoam/R100_deg30/bestIter_inflow'

# Time directory to read (last simpleFoam time step)
TIME_STR  = "600"

# Wall-normal height of the extraction slice [same length units as the mesh]
H         = 24.0

# Number of output points along the streamwise direction
N_PTS     = 1001

# Output CSV file (None → auto-named "streamwise_slice_h<H>.csv" next to this script)
OUT_CSV   = None

# --- Geometry (read from params.py so it stays in sync with the mesh) --------
# Folder containing params.py. Change this to load params from another folder.
# May be absolute, or relative to this script. Defaults to the script's folder.
import pathlib
PARAMS_DIR = '/lustre/iwst/iwst128h/Openfoam/R100_deg30/BO_GP_onset4'

_params_dir = pathlib.Path(PARAMS_DIR)
if not _params_dir.is_absolute():
    _params_dir = (pathlib.Path(__file__).resolve().parent / _params_dir).resolve()
sys.path.insert(0, str(_params_dir))
from params import Lx as _Lx, plane_length as _plane_length, R_wall as _R_wall

R_WALL    = _R_wall          # wall radius of curvature
X_TRANS   = _plane_length    # streamwise x where straight section ends / curved begins
CX        = _plane_length    # arc centre x
CY        = -_R_wall         # arc centre y
ALPHA_MAX = (_Lx - _plane_length) / _R_wall  # total arc angle [rad]

# ===========================================================================


# ---------------------------------------------------------------------------
# OpenFOAM ASCII field reader
# ---------------------------------------------------------------------------

def read_of_vector_field(path):
    """Read internalField of an OpenFOAM ASCII volVectorField. Returns (N,3) array."""
    with open(path, "r") as f:
        text = f.read()
    # Find the internalField block
    m = re.search(r'internalField\s+nonuniform\s+List<vector>\s*\n\s*(\d+)\s*\n\s*\(', text)
    if not m:
        raise ValueError(f"Cannot parse internalField in {path}")
    n_cells = int(m.group(1))
    start = m.end()
    # Read n_cells lines of "(x y z)"
    lines = text[start:].splitlines()
    data = []
    for line in lines:
        line = line.strip()
        if line.startswith("(") and line.endswith(")"):
            vals = line[1:-1].split()
            if len(vals) == 3:
                data.append([float(v) for v in vals])
            if len(data) == n_cells:
                break
    if len(data) != n_cells:
        raise ValueError(f"Expected {n_cells} vectors, got {len(data)} in {path}")
    return np.array(data)


def read_of_vector_field_components(path):
    """Read internalField of an OpenFOAM ASCII volVectorField. Returns (N,3) array."""
    return read_of_vector_field(path)


# ---------------------------------------------------------------------------
# Arc-length helpers
# ---------------------------------------------------------------------------


def arc_angle_from_xy(x, y):
    """Convert Cartesian (x,y) in the curved section to arc angle theta."""
    dx = x - CX
    dy = y - CY
    r  = np.sqrt(dx**2 + dy**2)
    theta = np.arcsin(dx / r)   # angle measured from the bottom-vertical
    return theta, r


def arc_locus_at_height(h, n_pts_straight=400, n_pts_curved=601):
    """
    Return arrays (s, x, y) for a curve at constant wall-normal distance h
    from the bottom wall, spanning the full domain.

    Straight section: y = h, x in [0, plane_length]
    Curved section:   concentric arc at radius R_wall + h
    """
    # Straight section
    x_str = np.linspace(0.0, X_TRANS, n_pts_straight)
    y_str = np.full_like(x_str, h)
    s_str = x_str.copy()          # arc-length = x in straight section

    # Curved section
    R_slice = R_WALL + h
    theta   = np.linspace(0.0, ALPHA_MAX, n_pts_curved)
    x_cur   = CX + R_slice * np.sin(theta)
    y_cur   = CY + R_slice * np.cos(theta)
    s_cur   = X_TRANS + R_WALL * theta   # arc-length uses R_wall (wall arc)

    # Combine (drop duplicate at transition)
    x_all = np.concatenate([x_str, x_cur[1:]])
    y_all = np.concatenate([y_str, y_cur[1:]])
    s_all = np.concatenate([s_str, s_cur[1:]])

    return s_all, x_all, y_all


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description="Extract streamwise slice from OpenFOAM result")
    parser.add_argument("--case",   default=CASE_DIR,  help="Path to OFcase directory")
    parser.add_argument("--time",   default=TIME_STR,  help="Time directory")
    parser.add_argument("--height", default=H,    type=float, help="Wall-normal height h")
    parser.add_argument("--npts",   default=N_PTS, type=int,  help="Number of output points")
    parser.add_argument("--out",    default=OUT_CSV,   help="Output CSV filename")
    args = parser.parse_args()

    case_dir = args.case
    time_str = args.time
    h        = args.height
    n_pts    = args.npts
    out_csv  = args.out or f"streamwise_slice_h{h:.0f}.csv"

    # -----------------------------------------------------------------------
    # Load cell centres and velocity from decomposed processor directories
    # -----------------------------------------------------------------------
    proc_dirs = sorted(
        [d for d in os.listdir(case_dir) if re.match(r"processor\d+$", d)],
        key=lambda d: int(d.replace("processor", ""))
    )

    if not proc_dirs:
        # Try reconstructed case
        c_path = os.path.join(case_dir, "0", "C")
        u_path = os.path.join(case_dir, time_str, "U")
        if not os.path.isfile(c_path) or not os.path.isfile(u_path):
            sys.exit(f"No processor directories and no reconstructed {time_str}/U found in {case_dir}.")
        print(f"Reading reconstructed fields from {case_dir}/0/C and {case_dir}/{time_str}/U ...")
        C_all = read_of_vector_field(c_path)
        U_all = read_of_vector_field(u_path)
    else:
        print(f"Reading {len(proc_dirs)} processor directories ...")
        C_list, U_list = [], []
        for proc in proc_dirs:
            c_path = os.path.join(case_dir, proc, "0",       "C")
            u_path = os.path.join(case_dir, proc, time_str,  "U")
            if not os.path.isfile(c_path):
                sys.exit(f"Missing cell centres: {c_path}")
            if not os.path.isfile(u_path):
                sys.exit(f"Missing velocity field: {u_path}")
            C_list.append(read_of_vector_field(c_path))
            U_list.append(read_of_vector_field(u_path))
        C_all = np.vstack(C_list)
        U_all = np.vstack(U_list)
        print(f"  Total cells loaded: {len(C_all)}")

    cx = C_all[:, 0]
    cy = C_all[:, 1]
    Ux = U_all[:, 0]
    Uy = U_all[:, 1]

    # -----------------------------------------------------------------------
    # Build 2-D interpolators in Cartesian (x, y) space
    # Only use cells within a generous band around the slice height h
    # to keep the interpolation fast and well-conditioned.
    # -----------------------------------------------------------------------
    print(f"Building 2-D interpolator over {len(cx)} cells ...")
    interp_Ux = LinearNDInterpolator(np.column_stack([cx, cy]), Ux)
    interp_Uy = LinearNDInterpolator(np.column_stack([cx, cy]), Uy)

    # -----------------------------------------------------------------------
    # Compute locus at height h and interpolate
    # -----------------------------------------------------------------------
    n_str  = max(400, n_pts // 3)
    n_cur  = n_pts - n_str + 1
    s_all, x_all, y_all = arc_locus_at_height(h, n_pts_straight=n_str,
                                               n_pts_curved=n_cur)

    # Trim to exact n_pts
    idx = np.round(np.linspace(0, len(s_all) - 1, n_pts)).astype(int)
    s_out = s_all[idx]
    x_out = x_all[idx]
    y_out = y_all[idx]

    print(f"Interpolating at {len(s_out)} points along h={h} locus ...")
    u_out = interp_Ux(x_out, y_out)
    v_out = interp_Uy(x_out, y_out)
    w_out = np.zeros_like(u_out)

    n_nan = np.sum(np.isnan(u_out))
    if n_nan > 0:
        print(f"  {n_nan} NaN value(s) at domain endpoints (no cell centre there) — "
              f"filling with nearest valid value.")
        # Forward-fill then backward-fill
        valid = ~np.isnan(u_out)
        idx_valid = np.where(valid)[0]
        fill_idx  = np.searchsorted(idx_valid, np.arange(len(u_out)), side="left")
        fill_idx  = np.clip(fill_idx, 0, len(idx_valid) - 1)
        u_out = np.where(valid, u_out, u_out[idx_valid[fill_idx]])
        v_out = np.where(valid, v_out, v_out[idx_valid[fill_idx]])

    # -----------------------------------------------------------------------
    # Write CSV
    # -----------------------------------------------------------------------
    print(f"Writing {out_csv} ...")
    with open(out_csv, "w") as f:
        f.write("s,u,v,w\n")
        for s, u, v, w in zip(s_out, u_out, v_out, w_out):
            f.write(f"{s},{u},{v},{w}\n")

    print(f"Done. Arc-length range: {s_out[0]:.3f} .. {s_out[-1]:.3f}")
    print(f"      Ux range: {np.nanmin(u_out):.4f} .. {np.nanmax(u_out):.4f}")
    print(f"      Uy range: {np.nanmin(v_out):.4f} .. {np.nanmax(v_out):.4f}")


if __name__ == "__main__":
    main()
