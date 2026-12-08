#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Central parameter file for this BO-GP TBL optimization setup.
#
# Together with OFcase/system/yTopParams.in (which holds the spline-related
# quantities that are regenerated every BO iteration by
# OFpre.main_pre.write_yTopParams), this is the ONLY file that needs editing
# to adapt the run to a new case/domain -- driver_BOGP.py, gpOptim/gpOpt_TBL.py
# and OFpre/main_pre.py all import their settings from here.
###############################################################################
import math

# %% --- Driver / OpenFOAM case settings (used in driver_BOGP.py) ------------
iStart = 13              # 12 warm-starts re-seeded under the WEIGHTED objective (reseed_weighted); BO starts here
iEnd   = 200         # 8-D search needs more evals than the 7-D case

# in_exc (inlet exclusion fraction) is AUTO-COMPUTED from the geometry below so
# it always lands behind the FPG spike at the straight→curved transition -- see
# the "Objective inlet exclusion" section just after the streamwise geometry.
out_exc = 0.1         # fraction of the domain length excluded from the objective near the outlet

U_infty    = 1            # free-stream velocity
delta99_in = 5.86          # inflow boundary-layer thickness

# %% --- Streamwise geometry & resolution -----------------------------------
# Domain = straight inlet (length plane_length) + curved arc (angle alpha).
# Change `plane_length` to lengthen/shorten the straight part; Lx, Nx and the
# spline control points LX_CP all auto-adapt, and the streamwise cell size
# stays fixed at _dx_ref (so the mesh resolution is unchanged).
plane_length = 70.0                  # straight inlet length  ← change this
R_wall       = 610.0                  # radius of curvature of the bottom wall
_alpha       = math.pi / 6.0          # total arc angle (30 deg for this case)
_curved_len  = R_wall * _alpha        # curved-section arc length (fixed by R_wall, alpha)
Lx           = plane_length + _curved_len   # total streamwise domain length

_dx_ref      = 325.0 / 274            # reference streamwise cell size (≈1.186)
Nx_straight  = int(round(plane_length / _dx_ref))  # cells in straight section
Nx_curved    = int(round(_curved_len  / _dx_ref))  # cells in curved section
Nx           = Nx_straight + Nx_curved             # total streamwise cells

# Straight tail (recovery) section appended *behind* the curved part.  It
# continues tangentially in the arc-outlet (outflow) direction, so the bottom
# wall stays slope-continuous (C1) at the junction.  The outflow patch is moved
# to the end of this tail.  Set tail_length = 0.0 to recover the no-tail domain.
# The streamwise cell size is kept at _dx_ref so resolution is unchanged.
tail_length  = 140.0                               # straight tail length (streamwise)
# The tail mesh COARSENS toward the outlet: the first tail cell matches the arc
# cell size (_dx_ref, so the junction stays smooth) and every following cell is
# tail_growth x the previous one.  Nx_tail and the simpleGrading expansion ratio
# (= last/first cell, used as the x-grading of the tail blocks) follow from that.
# Set tail_growth = 1.0 for a uniform tail.
tail_growth    = 1.04                               # streamwise cell-to-cell growth in the tail
Nx_tail        = int(round(math.log(1.0 + tail_length * (tail_growth - 1.0) / _dx_ref)
                           / math.log(tail_growth)))  # cells in the tail section
tail_expansion = tail_growth ** (Nx_tail - 1)      # simpleGrading x value (last/first cell)
# NOTE: Lx below is intentionally left as straight+curved length only (it sets
# the objective in_exc/out_exc windows over the region of interest); the tail is
# a downstream recovery/outflow buffer and is excluded from the objective.

# spline control points: 8 interior points, in DESCENDING arc-length order
# (LX_CP[0] -> theta2, nearest the outlet; LX_CP[-1] -> theta9, just after the
#  start of the curve).
#
# These are the original 5-point grid (curved arc split into 6 equal segments,
# k = 5,4,3,2,1) with extra points inserted where the response was most
# sensitive / where the residual concentrated:
#   k = 4.5  -> between old theta3/theta2 (outlet-approach; corr -0.29/-0.26)
#   k = 1.5  -> between old theta6/theta5 (curvature onset / post-FPG recovery)
#   k = 0.5  -> NEW (p8 run): just downstream of the curve onset, to give the
#              spline authority over the FPG spike at the straight->curve
#              transition (carried ~40% of the p7 residual, see beta_diag).
# The inert middle point (old theta4, k=3, corr ~0) is left coarse on purpose.
# So in DESCENDING order the 8 positions (in units of _seg) are:
#   theta2 k=5.0 (outlet)  theta3 k=4.5*  theta4 k=4.0  theta5 k=3.0 (mid)
#   theta6 k=2.0  theta7 k=1.5*  theta8 k=1.0  theta9 k=0.5** (curve start)
#   (* = added in p7 run, ** = added in p8 run)
_seg  = _curved_len / 6.0
# Curved-arc control points (descending arc-length order; k in units of _seg):
#   theta2..theta9  -> k = 5, 4.5, 4, 3, 2, 1.5, 1, 0.5   (outlet -> just past onset)
# Straight/onset control points added to give the spline authority over the wall
# BEFORE and AT the curve onset (for a smooth ZPG through the onset):
#   theta10 -> k =  0.0   onset VERTEX (v5/v11) height -- now adjustable (was Ly)
#   theta11 -> k = -0.5   one interior point on the straight top edge (v4 -> v5)
# For k <= 0 the point lies over the FLAT inlet wall, so theta is simply the
# top-wall height (theta = Ly  =>  constant cross-section / ZPG).  The mapping
# theta -> (X, Y) is in OFpre/main_pre.py and is continuous across the onset.
LX_CP = [plane_length + k * _seg
         for k in (5, 4.5, 4, 3, 2, 1.5, 1, 0.5, 0.0, -0.5)]

# %% --- Objective inlet exclusion (now covers the onset control region) ------
# The top wall is now adjustable upstream of and at the curve onset via theta11
# (xi = plane_length - 0.5*_seg) and theta10 (xi = plane_length), so the old FPG
# spike at the straight->curved transition is controllable and should be SCORED,
# not skipped.  Start the objective BETWEEN the two new control points (a
# fraction `_in_exc_frac` of _seg upstream of the onset) so the approach and the
# onset are both in the objective, while still leaving an inlet buffer for the
# inflow BL to settle.  _in_exc_frac in (0, 0.5): 0 = at the onset (theta10),
# 0.5 = at theta11.  0.375 -> x_start ~ 50 (between theta11 ~43 and theta10 =70).
_in_exc_frac = 0.375
in_exc = (plane_length - _in_exc_frac * _seg) / Lx

# %% --- Objective weighting (drive a ZPG through the straight->curved inflow) -
# The objective is a WEIGHTED RMS of (beta - beta_target) over the scoring
# window (calc_obj in OFpost/main_post.py).  To prioritise a zero-pressure-
# gradient inflow from the straight inlet THROUGH the curve onset, stations up to
# x = obj_w_x_lo get the full weight obj_w_emph; the weight then ramps linearly
# back to 1 by x = obj_w_x_hi, a bit into the curve.  Downstream of x_hi every
# station counts equally (weight 1), as before.
#   * x here is the CARTESIAN streamwise coordinate (load_grid); the straight->
#     curved onset is at x = plane_length.
#   * obj_w_emph = 1.0 recovers the old UNIFORM objective exactly.
# Tune obj_w_emph up to push the optimiser harder onto the inflow/transition.
obj_w_emph = 10.0                      # weight on the straight + transition region (1 = uniform)
obj_w_x_lo = plane_length              # full emphasis up to the curve onset (x = plane_length)
obj_w_x_hi = plane_length + 1.5 * _seg  # ... ramping back to weight 1 by here (≈1.5 arc-segments in)

# %% --- Wall-normal geometry & resolution ----------------------------------
Ny_bot = int(31)          # cells in graded near-wall block (fixed, wall → LY_HALF)
Ly  = 61                # wall-normal domain height  ← only value to change
LY_HALF = 10.5            # near-wall progression limit (= delta_99 * 1.5, fixed)
_dy_ref = (122.0 - LY_HALF) / 80   # uniform cell size from reference case (Ly=122, Ny_top=80)
Ny_top = int(round((Ly - LY_HALF) / _dy_ref))  # auto-computed to keep dy ≈ _dy_ref
Ny     = Ny_bot + Ny_top  # total wall-normal cells
Nz  = int(1)              # number of cells in spanwise direction
tEnd = int(600)           # simpleFoam end time (pseudo-time / iterations)
nProcessors = 72          # number of MPI ranks for simpleFoam

# %% --- Bayesian-optimization / GP settings (used in gpOptim/gpOpt_TBL.py) --
sigma_d    = 0.001        # sdev of the white noise in the measured data
whichOptim = 'min'        # find 'max' or 'min' of f(x)?
kernelType = 'Matern52'   # 'RBF', 'Matern52'

# admissible range of the optimization parameters theta2..theta9
# (wall-normal distances [length units] from the curved bottom wall;
#  must stay positive so that r = R_wall + theta > R_wall, see write_yTopParams)
#
# theta = Ly  →  neutral (constant cross-section, ZPG)
# theta < Ly  →  converging channel (FPG)
# theta > Ly  →  diverging channel  (APG)
#
# Bounds centred on the feasible/good region found in the 5-pt run (good thetas
# ~60-62, floor R~0.43). Kept moderate -- the wide [57,64] box drove >50%
# diverged/separated runs in the 5-pt test. Narrow further after ~50-100 iters.
# NOTE: qBound[i] <-> LX_CP[i] <-> theta(i+2); keep the two lists in sync.
qBound = [
    # p1..p5 = DEVELOPED curve (x≈176-336), now deweighted (w≈1) and already near-ZPG.
    # Upper bound pulled 63->62.5 to back off the separation cliff (iter3 ok @63 vs
    # iter15 diverged @63); floor lifted (no good design sits below ~59.5).  Trade: a
    # touch less developed-curve ZPG for fewer diverged evals -- fine while deweighted.
    [59.5, 62.5],   # p1 theta2  developed curve; off the 63 cliff
    [59.5, 62.5],   # p2 theta3  developed curve
    [59.5, 62.5],   # p3 theta4  developed curve; off the 63 cliff
    [60.5, 61.5],   # p4 theta5  INERT (corr~0) -- pinned tight to free a BO dimension
    [59.5, 62.5],   # p5 theta6  developed curve; off the 63 cliff
    [56.0, 62.5],   # p6 theta7   early curve / recovery -- KEEP WIDE (transition)
    [58.5, 63.5],   # p7 theta8   upper 62.5 -> 63.5  (rails high)
    [55.0, 63.0],   # p8 theta9   lower 58.5 -> 55.0  (rails low)
    [59.0, 63.0],   # p9  theta10 onset vertex; NARROWED from [58.5,63.5] -- every good design keeps it ~61 (ZPG onset); p9>62 diverged (iter96). Focus BO near neutral.
    [59.0, 63.0],   # p10 theta11 straight-edge point; NARROWED from [58.5,63.5] -- see p9
]
beta_target_val = 0.0         # target Clauser parameter (0 = ZPG, 1 = mild APG)

nGPinit = 12              # = number of warm-start samples (warmstart_tail.py: 12 re-evaluated no-tail designs); BO starts right after
tol_b   = 0.1             # deviation between best f(x+) in two consecutive iterations (relative error)
tol_abs = 0.2             # absolute threshold on the best objective: convergence requires obj < tol_abs

# NOTE: the streamwise geometry constants (plane_length, R_wall, Lx, Nx,
# Nx_straight, Nx_curved, LX_CP) are all defined and auto-computed near the top
# of this file in the "Streamwise geometry & resolution" section.
