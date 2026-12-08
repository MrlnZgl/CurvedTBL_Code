#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
calc_skew.py

Approximate the boundary-layer displacement thickness at the inflow FROM YOUR
OWN INLET DATA and turn it into a SKEWED top wall for the straight
("rectangular") inflow block of the blockMeshDict.

Data used (nothing from the inflow-generator / DNS):
  - inlet velocity profile : OFcase/0/U_IC_new   (the U_inflow list that 0/U
                             actually imposes on the `inflow` patch)
  - wall-normal grid       : OFcase/constant/polyMesh/points  (inlet face y's)
  - viscosity nu           : OFcase/constant/transportProperties

Idea
----
The bottom wall carries a growing turbulent boundary layer.  With a flat top
wall the effective cross-section shrinks as delta* grows -> weak favourable
pressure gradient.  To keep U_e constant (ZPG) the top wall is displaced away
from the bottom wall at the rate the displacement thickness grows:

        slope = d(delta*)/dx

For a ZPG turbulent BL the momentum integral gives d(theta)/dx = cf/2, and with
delta* = H*theta (H ~ const over the short inflow):

        d(delta*)/dx ~ H * cf / 2

delta*, theta, H are integrated from YOUR inlet profile.  cf is estimated from
the near-wall slope of that same profile: tau_w = nu*(dU/dy)_wall, cf = tau_w/(0.5 Ue^2).
The top wall is `slip`, so only the bottom-wall BL contributes (no factor 2).

This is an APPROXIMATION (standard wind-tunnel "displacement body" correction);
it only needs the right growth rate, not an exact value.

Run:  python3 calc_skew.py
"""
import os
import re
import numpy as np

import params as P

PLANE_LENGTH = P.plane_length     # straight inflow length (x: 0 -> plane_length)
LY           = P.Ly               # current (flat) top-wall height

HERE   = os.path.dirname(os.path.abspath(__file__))
UFILE  = os.path.join(HERE, "OFcase", "0", "U_IC_new")
POINTS = os.path.join(HERE, "OFcase", "constant", "polyMesh", "points")
TRANSP = os.path.join(HERE, "OFcase", "constant", "transportProperties")


def read_inlet_U(path, key="U_inflow"):
    """Streamwise (Ux) component of the `key` nonuniform vector list."""
    txt = open(path).read()
    block = txt.split(key, 1)[1]                 # after the list name
    block = block[block.index("(") + 1:]         # inside the outer '('
    block = block[:block.index(");")]            # up to the closing ');'
    vecs = re.findall(r"\(\s*([-\d.eE+]+)\s+[-\d.eE+]+\s+[-\d.eE+]+\s*\)", block)
    return np.array([float(v) for v in vecs])


def read_inlet_y(path):
    """Sorted wall-normal node coordinates of the inlet edge (x=0, z=0)."""
    txt = open(path).read()
    body = txt.split("(", 1)[1]
    pts = re.findall(r"\(([-\d.eE+ ]+)\)", body)
    Q = np.array([[float(v) for v in p.split()] for p in pts if len(p.split()) == 3])
    m = (np.abs(Q[:, 0]) < 1e-9) & (np.abs(Q[:, 2]) < 1e-9)
    return np.unique(np.round(Q[m, 1], 9))


def read_nu(path):
    txt = open(path).read()
    m = re.search(r"\bnu\b[^;]*?\]\s*([-\d.eE+]+)\s*;", txt)
    return float(m.group(1))


def main():
    U   = read_inlet_U(UFILE)          # face-centre Ux, one per inlet cell
    yn  = read_inlet_y(POINTS)         # node y's  (Ncell+1 of them)
    nu  = read_nu(TRANSP)

    if len(yn) != len(U) + 1:
        raise SystemExit(f"grid/profile mismatch: {len(U)} U values vs "
                         f"{len(yn)} y-nodes ({len(yn)-1} cells)")

    yc = 0.5 * (yn[:-1] + yn[1:])      # cell-centre y (matches U order)
    dy = np.diff(yn)                   # cell heights
    Ue = U[-1]                         # free-stream velocity (slip-wall plateau)

    # discrete integral thicknesses (sum over cells, exact for the mesh)
    delta_star = np.sum((1.0 - U / Ue) * dy)
    theta      = np.sum((U / Ue) * (1.0 - U / Ue) * dy)
    H = delta_star / theta

    # cf from the near-wall slope of YOUR profile (U(0)=0 at the wall)
    tau_w = nu * U[0] / yc[0]
    cf = tau_w / (0.5 * Ue ** 2)

    # ZPG momentum-integral growth rate
    slope = H * cf / 2.0
    rise  = slope * PLANE_LENGTH
    angle_deg = np.degrees(np.arctan(slope))

    # --- report -------------------------------------------------------------
    print("=" * 64)
    print(" Inflow BL integral quantities  (from YOUR U_IC_new + mesh)")
    print("=" * 64)
    print(f"  inlet cells              = {len(U)}")
    print(f"  U_e (freestream)         = {Ue:.6f}")
    print(f"  nu                       = {nu:.6g}")
    print(f"  delta*                   = {delta_star:.4f}")
    print(f"  theta                    = {theta:.4f}")
    print(f"  shape factor H           = {H:.4f}")
    print(f"  tau_w (estimated)        = {tau_w:.6g}")
    print(f"  cf  = 2 tau_w / Ue^2     = {cf:.6f}")
    print()
    print("=" * 64)
    print(" Top-wall skew over the straight inflow  (ZPG correction)")
    print("=" * 64)
    print(f"  slope  d(delta*)/dx      = {slope:.6f}")
    print(f"  angle                    = {angle_deg:.4f} deg")
    print(f"  inflow length            = {PLANE_LENGTH:.4f}")
    print(f"  total rise over inflow   = {rise:.4f}")
    print()

    # --- vertex coordinates -------------------------------------------------
    # Straight-inflow top-wall vertices:
    #   4 (0, Ly, 0)  5 (plane_length, Ly, 0)  10 (0, Ly, 1)  11 (plane_length, Ly, 1)
    # Option B (recommended): keep transition (5/11) at Ly, lower inlet (4/10).
    #   -> only the inlet moves; curved-section top spline stays untouched.
    # Option A: keep inlet at Ly, raise transition (5/11) -> would also require
    #   re-fitting the curved-section spline that starts at vertex 5.
    y_inlet_B = LY - rise
    y_trans_A = LY + rise

    print("=" * 64)
    print(" blockMeshDict vertices")
    print("=" * 64)
    print(" Current (flat):")
    print(f"    (   0           {LY:<10.5g} 0 )   //  4  inlet, top")
    print(f"    ( {PLANE_LENGTH:<11.5g} {LY:<10.5g} 0 )   //  5  transition, top")
    print(f"    (   0           {LY:<10.5g} 1 )   // 10  inlet, top")
    print(f"    ( {PLANE_LENGTH:<11.5g} {LY:<10.5g} 1 )   // 11  transition, top")
    print()
    print(" --- Option B (RECOMMENDED: lower inlet, keep transition = Ly) ---")
    print(f"    (   0           {y_inlet_B:<10.5g} 0 )   //  4  inlet, top  (Ly - rise)")
    print(f"    ( {PLANE_LENGTH:<11.5g} {LY:<10.5g} 0 )   //  5  transition, top (unchanged)")
    print(f"    (   0           {y_inlet_B:<10.5g} 1 )   // 10  inlet, top  (Ly - rise)")
    print(f"    ( {PLANE_LENGTH:<11.5g} {LY:<10.5g} 1 )   // 11  transition, top (unchanged)")
    print()
    print(" --- Option A (raise transition; needs curved section adjusting) ---")
    print(f"    (   0           {LY:<10.5g} 0 )   //  4  inlet, top (unchanged)")
    print(f"    ( {PLANE_LENGTH:<11.5g} {y_trans_A:<10.5g} 0 )   //  5  transition, top (Ly + rise)")
    print(f"    (   0           {LY:<10.5g} 1 )   // 10  inlet, top (unchanged)")
    print(f"    ( {PLANE_LENGTH:<11.5g} {y_trans_A:<10.5g} 1 )   // 11  transition, top (Ly + rise)")
    print("=" * 64)


if __name__ == "__main__":
    main()
