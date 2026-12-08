#!/usr/bin/env python3
"""
Compare beta computed from WALL pressure vs MIDLINE (core) pressure for a
stored iteration.  Reads storage/current/<iter>/ directly (never touches OFcase).

Usage:  python3 beta_wallmid.py [iter]   (default 176)
"""
import sys, pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ITER = int(sys.argv[1]) if len(sys.argv) > 1 else 176
root = pathlib.Path(__file__).resolve().parent
sys.path.append(str(root)); sys.path.append(str(root / "OFpost"))

from params import (in_exc, out_exc, U_infty, delta99_in, Nx, Ny, Nz, tEnd,
                    Nx_straight, Nx_curved, Ny_bot, Ny_top, delta99_in as d99)
from OFpost import main_post as mp

case = str(root / "storage" / "current" / str(ITER))
nu = mp.getNu(case)
xc, xc_2d, yc, x, y = mp.load_grid(case, Nx_s=Nx_straight, Nx_c=Nx_curved,
                                   Ny_bot=Ny_bot, Ny_top=Ny_top, Nz=1)
U, V, p, tau_w = mp.load_data(tEnd, case, Nx_s=Nx_straight, Nx_c=Nx_curved,
                              Ny_bot=Ny_bot, Ny_top=Ny_top, Nz=1)
Re_theta, beta_wall, deltaStar, dpdx_wall, delta99 = \
    mp.bl_calc(Nx, Ny, Nz, U_infty, nu, xc, xc_2d, yc, U, p, tau_w)

# arc length along the bottom wall (same as in bl_calc)
_ds = np.sqrt(np.diff(xc)**2 + np.diff(yc[0, :])**2)

# prefactor (deltaStar/tau_w), midpoint-averaged exactly as bl_calc does
pref = np.array([np.mean(deltaStar[i] + deltaStar[i+1]) /
                 np.mean(tau_w[i] + tau_w[i+1]) for i in range(Nx-1)])

def beta_from_row(rows):
    prow = p[rows, :].mean(axis=0) if hasattr(rows, "__len__") else p[rows, :]
    dpdx = np.diff(prow) / _ds
    return pref * dpdx, dpdx

beta_mid, dpdx_mid = beta_from_row([int(Ny/2-1), int(Ny/2)])     # core
# "edge of BL" row: first cell row above local delta99 — approximate with a fixed
# row near top of the near-wall block (Ny_bot) which is ~1.5*d99, just outside BL
beta_edge, dpdx_edge = beta_from_row(Ny_bot)

def obj_of(beta):
    return mp.calc_obj(x, beta, in_exc, out_exc)

print("iter %d" % ITER)
print("  obj (WALL)    = %.4f" % obj_of(beta_wall))
print("  obj (MIDLINE) = %.4f" % obj_of(beta_mid))
print("  obj (BL-EDGE@row%d) = %.4f" % (Ny_bot, obj_of(beta_edge)))
print("  ||dpdx_wall-dpdx_mid||/||dpdx_wall|| = %.3f"
      % (np.linalg.norm(dpdx_wall - dpdx_mid) / np.linalg.norm(dpdx_wall)))

xb = 0.5 * (xc[:-1] + xc[1:]) / d99
i0 = int(in_exc * Nx); i1 = -int(out_exc * Nx) + 1

plt.figure(figsize=(11, 5))
plt.axhline(0, color="k", ls="--", lw=1)
plt.plot(xb, beta_wall, "b-", lw=1.5, label="beta (WALL pressure)")
plt.plot(xb, beta_mid, "r-", lw=1.5, label="beta (MIDLINE/core)")
plt.plot(xb, beta_edge, "g-", lw=1.0, alpha=0.7, label="beta (BL-edge row)")
plt.axvspan(xb[0], xb[i0], color="gray", alpha=0.3)
plt.axvspan(xb[i1-1], xb[-1], color="gray", alpha=0.3)
plt.ylim(-3, 3)
plt.xlabel(r"$x/\delta_{99}^{in}$"); plt.ylabel(r"$\beta$")
plt.title("iter %d: wall vs core pressure-gradient beta" % ITER)
plt.legend(); plt.grid(alpha=0.3)
out = str(root / ("beta_wallmid_%d.png" % ITER))
plt.savefig(out, dpi=130, bbox_inches="tight")
print("saved:", out)
