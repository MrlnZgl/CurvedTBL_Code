#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
OFpost/main_post.py
called from driver_BOGP.py

calculate beta
calculate objective
save data to D.PATH2DATA
save beta & U contour to D.PATH2FIGS

NOTE: change ylim in save_beta() if you need
"""

# %% import libraries
import numpy as np
import sys
import matplotlib
matplotlib.use('PDF') # AGG for png ?
import matplotlib.pyplot as plt
from scipy import interpolate, integrate
import subprocess
from mpl_toolkits.axes_grid1 import make_axes_locatable

# default setting for figures
from matplotlib import rc
plt.rcParams["font.size"] = 20
rc('text', usetex=False)
#plt.rcParams['font.family'] = 'Times New Roman'
#plt.rcParams['xtick.direction'] = 'in'
#plt.rcParams['ytick.direction'] = 'in'

import pathlib
current_dir = pathlib.Path(__file__).resolve().parent
sys.path.append( str(current_dir) + '/../gpOptim' )
sys.path.append( str(current_dir) + '/..' )
import gpOpt_TBL
import driver_BOGP as D
from params import beta_target_val, Nx_straight, Nx_curved, plane_length, R_wall

# %% logging
import logging
# # create logger
logger = logging.getLogger("OFpost/main_post.py")
if (logger.hasHandlers()):
    logger.handlers.clear()
logger.setLevel(logging.INFO)

def add_handler():
    # create console handler and set level to debug
    ch = logging.StreamHandler()
    ch.setLevel(logging.INFO)
    formatter = logging.Formatter('%(name)s - %(funcName)s - %(levelname)s - %(message)s')
    ch.setFormatter(formatter)
    # if not logger.handlers:
    #     logger.addHandler(ch)
    logger.addHandler(ch)

add_handler()

# %% global variables

# %% functions
def getNu(path2case):
    """
    Parameters
    ----------

    Returns
    -------
    nu : float
    """
    logger.debug("read nu from %s/constant/transportProperties" % path2case)
    try:
        with open("%s/constant/transportProperties" % path2case) as f:
            s_line = f.readlines()
        nu = float(s_line[19][33:-2]) # NEED TO BE TUNED
    except:
        logger.error("couldn't read %s/constant/transportProperties" % path2case)
        sys.exit(1)
    logger.info("################### nu = %g ##################" % nu)
    return nu

def load_grid_orig(Nx, Ny, Nz, path2case):
    """
    Parameters
    ----------
    arguments
    Nx : int
    Ny : int
    Nz : int
    path2case

    Returns
    -------
    xc : np.array, Nx
    yc : np.array, Ny*Nx
    x : np.array, Nx+1
    y : np.array, (Ny+1)*(Nx+1)
    """
    
    ndata = Nx*Ny*Nz
    logger.info("ndata = %s" %ndata)
    #ndata = 22468
    # cell centres
    b = 'sed \'1,21d\' %s/0/C | '  % path2case
    c = 'head -%s | sed -e \'s/(//g\' | sed -e \'s/)//g\' > ./Cdata' % (ndata)
    a = b+c
    try:
        logger.debug(a)
        subprocess.check_call(a, shell=True)
    except:
        logger.error("coundn't load %s/0/C" % path2case)
        sys.exit(1)
    
    grid = np.loadtxt('./Cdata')

    xc = grid[:Nx,0]
    yc = grid[:,1]
    yc = yc.reshape([Ny,Nx])
    # grid data structure
    # Nx*Ny*Nz
    
    # points
    b='sed \'1,20d\' %s/constant/polyMesh/points | '  % path2case
    c='head -%s | sed -e \'s/(//g\' | sed -e \'s/)//g\' > ./pointsdata'\
        % (int((Nx+1)*(Ny+1)*(Nz+1)))
    a= b+c
    try:
        logger.debug(a)
        subprocess.check_call(a, shell=True)
    except:
        logger.error("coundn't load %s/constant/polyMesh/points" % path2case)
        sys.exit(1)
    
    grid=np.loadtxt('./pointsdata')
    x = grid[0:Nx+1,0]
    y = np.concatenate([grid[:int((Nx+1)*(Ny/2+1)),1],
        grid[int((Nx+1)*(Ny/2+1)*(Nz+1)):int((Nx+1)*(Ny/2+1)*(Nz+1)+(Nx+1)*(Ny/2)),1]])
    y = y.reshape([Ny+1,Nx+1])
    
    logger.debug("delete temporary files")
    subprocess.check_call('rm ./Cdata', shell=True)
    subprocess.check_call('rm ./pointsdata', shell=True)
    
    return xc, yc, x, y

def _centres_to_faces(c):
    """
    Berechnet Gitterpunkte (Faces) aus Zellmittelpunkten durch
    lineare Interpolation + Extrapolation an den Rändern.
    
    c : 1D array der Länge N  (Zellmittelpunkte)
    →   1D array der Länge N+1 (Gitterpunkte)
    """
    f = np.zeros(len(c) + 1)
    f[1:-1] = 0.5 * (c[:-1] + c[1:])          # Mittelpunkte zwischen Zentren
    f[0]    = c[0]  - 0.5 * (c[1]  - c[0])    # linker  Rand: extrapolieren
    f[-1]   = c[-1] + 0.5 * (c[-1] - c[-2])   # rechter Rand: extrapolieren
    return f


def load_grid(path2case, Nx_s=274, Nx_c=274, Ny_bot=31, Ny_top=10, Nz=1):
    """
    Adapted for curved TBL mesh with 4 blocks:
      Block 0: straight, bottom  (Nx_s × Ny_bot)
      Block 1: straight, top     (Nx_s × Ny_top)
      Block 2: curved,  bottom   (Nx_c × Ny_bot)
      Block 3: curved,  top      (Nx_c × Ny_top)

    Returns
    -------
    xc : (Nx_total,)          x-Koordinaten der Zellmittelpunkte (1. Reihe)
    yc : (Ny_total, Nx_total) y-Koordinaten aller Zellmittelpunkte
    """
    Nx_total = Nx_s + Nx_c          # 548
    Ny_total = Ny_bot + Ny_top      # 41
    ndata    = Nx_total * Ny_total  # 22468  (Nz=1)

    # Zellgröße der Blöcke
    n0 = Nx_s * Ny_bot   # 8494
    n1 = Nx_s * Ny_top   # 2740
    n2 = Nx_c * Ny_bot   # 8494
    n3 = Nx_c * Ny_top   # 2740

    logger.info("ndata = %d  (Nx=%d, Ny=%d)" % (ndata, Nx_total, Ny_total))

    # ── 1. Zellmittelpunkte lesen ────────────────────────────────────────────
    b = "sed '1,21d' %s/0/C | "  % path2case
    c = "head -%d | sed -e 's/(//g' | sed -e 's/)//g' > ./Cdata" % ndata
    try:
        subprocess.check_call(b + c, shell=True)
    except:
        logger.error("couldn't load %s/0/C" % path2case)
        sys.exit(1)

    grid = np.loadtxt('./Cdata')    # shape: (22468, 3)

    # ── 2. Blöcke trennen und reshapen ──────────────────────────────────────
    # Innerhalb jedes Blocks: x-Index variiert schneller als y-Index
    #   → reshape mit [Ny_block, Nx_block]
    bl0_x = grid[0       : n0,          0].reshape([Ny_bot, Nx_s])
    bl0_y = grid[0       : n0,          1].reshape([Ny_bot, Nx_s])

    bl1_x = grid[n0      : n0+n1,       0].reshape([Ny_top, Nx_s])
    bl1_y = grid[n0      : n0+n1,       1].reshape([Ny_top, Nx_s])

    bl2_x = grid[n0+n1   : n0+n1+n2,   0].reshape([Ny_bot, Nx_c])
    bl2_y = grid[n0+n1   : n0+n1+n2,   1].reshape([Ny_bot, Nx_c])

    bl3_x = grid[n0+n1+n2: n0+n1+n2+n3, 0].reshape([Ny_top, Nx_c])
    bl3_y = grid[n0+n1+n2: n0+n1+n2+n3, 1].reshape([Ny_top, Nx_c])

    # ── 3. Blöcke zusammensetzen ─────────────────────────────────────────────
    # Linke Hälfte (gerade):  [Ny_total, Nx_s]
    left_x  = np.vstack([bl0_x, bl1_x])
    left_y  = np.vstack([bl0_y, bl1_y])

    # Rechte Hälfte (gebogen): [Ny_total, Nx_c]
    right_x = np.vstack([bl2_x, bl3_x])
    right_y = np.vstack([bl2_y, bl3_y])

    # Komplettes Gitter: [Ny_total, Nx_total]
    xc_2d = np.hstack([left_x, right_x])   # x aller Zellmittelpunkte
    yc    = np.hstack([left_y, right_y])   # y aller Zellmittelpunkte

    xc = xc_2d[0, :]   # x-Koordinaten entlang der ersten Wandreihe
    
        # ── 4. x: Gitterpunkte in streamwise Richtung ────────────────────────────
    # xc hat Shape (Nx_total,) → x hat Shape (Nx_total+1,)
    x = _centres_to_faces(xc)

    # ── 5. y: Gitterpunkte in Wandnormalenrichtung ───────────────────────────
    # yc hat Shape (Ny_total, Nx_total)
    # y  hat Shape (Ny_total+1, Nx_total+1)
    Ny_total, Nx_total = yc.shape
    y = np.zeros((Ny_total + 1, Nx_total + 1))

    # Spaltenweise: für jede x-Position die y-Faces berechnen
    for i in range(Nx_total):
        y[:, i] = _centres_to_faces(yc[:, i])

    # Letzte Spalte: analog zur vorletzten (Randextrapolation)
    y[:, -1] = y[:, -2] + (y[:, -2] - y[:, -3])

    subprocess.check_call('rm ./Cdata', shell=True)

    logger.info("grid loaded: xc %s, yc %s" % (str(xc.shape), str(yc.shape)))
    return xc, xc_2d, yc, x, y

def load_data_orig(Nx, Ny, Nz, t, path2case):
    """
    Parameters
    ----------    
    arguments
    Nx : int
    Ny : int
    Nz : int
    t : int

    Returns
    -------
    Ux : np.array, Ny*Nx
    Uy : np.array, Ny*Nx
    p : np.array, Ny*Nx
    tau_w : np.array, Nx
    """
    ndata = Nx*Ny*Nz
    
    datalist = ('Ux','Uy','p')
    # make output file name
    nList = len(datalist)
    data = np.zeros((nList,ndata)) # dataname, maindata
    
    tail = np.array(["data%d" % t ]*nList)
    tmp1 = np.core.defchararray.add(datalist,tail)
    for i in range(nList):
        b = 'sed \'1,22d\' %s/%d/%s | ' % (path2case,t,datalist[i]) # delete 1-22 rows
        c = 'head -%d > ./%s' % (ndata, tmp1[i])
        a = b+c
        try:
            logger.debug(a)
            subprocess.check_call(a, shell=True)
            data[i,:] = np.loadtxt('./%s' % tmp1[i])
            subprocess.check_call('rm ./%s' % tmp1[i], shell=True)
        except:
            logger.error("Executed ReconstructPar?")
            sys.exit(1)

    Ux = data[0,:]
    Uy = data[1,:]
    p = data[2,:]
    # nut = data[3,:]
    # k = data[4,:]
    # omega = data[5,:]
    
    Ux = Ux.reshape([Ny,Nx])
    Uy = Uy.reshape([Ny,Nx])
    p = p.reshape([Ny,Nx])
    # nut = nut.reshape([Ny,Nx])
    # k = k.reshape([Ny,Nx])
    # omega = omega.reshape([Ny,Nx])
    
    # make output file name
    datalist = 'wallShearStress'
    
    tmp1 = '%sdata%d' % (datalist,t)
    b = 'sed \'1,29d\' %s/%d/%s | ' % (path2case,t,datalist) # delete 1-29 rows
    c = 'head -%d | sed -e \'s/(//g\' | sed -e \'s/)//g\' > ./%s' % (Nx, tmp1)
    a = b+c
    try:
        logger.debug(a)
        subprocess.check_call(a, shell=True)
        wallShearStress = np.loadtxt('./%s' % tmp1)
        subprocess.check_call('rm ./%s' % tmp1, shell=True)
    except:
        logger.error("coundn't load %s/%d/%s" % (path2case,t,datalist))
        sys.exit(1)
    
    tau_w = np.abs(wallShearStress[:,0]) # T_12
    
    return Ux, Uy, p, tau_w

def _read_wall_patch_field(fname, patchName):
    """
    Parse an OpenFOAM volVectorField file and return the nonuniform
    List<vector> values for the named boundary patch as an (N, 3) array.
    Works regardless of header length or file structure.
    """
    with open(fname) as f:
        lines = f.readlines()

    # Find the line that contains exactly the patch name (trimmed)
    patch_start = None
    for i, line in enumerate(lines):
        if line.strip() == patchName:
            patch_start = i
            break
    if patch_start is None:
        raise ValueError("Patch '%s' not found in %s" % (patchName, fname))

    # Scan forward to 'nonuniform List<vector>'
    for i in range(patch_start, len(lines)):
        if 'nonuniform' in lines[i] and 'List' in lines[i]:
            break

    # Next non-blank line is the element count
    i += 1
    while lines[i].strip() == '':
        i += 1
    n = int(lines[i].strip())

    # Skip the opening '('
    i += 1
    while lines[i].strip() != '(':
        i += 1
    i += 1  # first data line

    data = []
    for _ in range(n):
        vals = lines[i].strip().strip('()').split()
        data.append([float(v) for v in vals])
        i += 1

    return np.array(data)


def load_data(t, path2case, Nx_s=274, Nx_c=274, Ny_bot=31, Ny_top=10, Nz=1):
    """
    Parameters
    ----------
    t         : int   – Zeitschritt
    path2case : str
    Returns
    -------
    Ux    : (Ny_total, Nx_total)
    Uy    : (Ny_total, Nx_total)
    p     : (Ny_total, Nx_total)
    tau_w : (Nx_total,)           – Wandschubspannung entlang der Wand
    """
    Nx_total = Nx_s + Nx_c      # 548
    Ny_total = Ny_bot + Ny_top  # 41
    ndata    = Nx_total * Ny_total

    n0 = Nx_s * Ny_bot
    n1 = Nx_s * Ny_top
    n2 = Nx_c * Ny_bot
    n3 = Nx_c * Ny_top

    # ── Hilfsfunktion: 1D Array → 2D Block-Struktur ──────────────────────────
    def _blocks_to_2d(arr):
        bl0 = arr[0       :n0          ].reshape([Ny_bot, Nx_s])
        bl1 = arr[n0      :n0+n1       ].reshape([Ny_top, Nx_s])
        bl2 = arr[n0+n1   :n0+n1+n2   ].reshape([Ny_bot, Nx_c])
        bl3 = arr[n0+n1+n2:n0+n1+n2+n3].reshape([Ny_top, Nx_c])
        left  = np.vstack([bl0, bl1])   # (Ny_total, Nx_s)
        right = np.vstack([bl2, bl3])   # (Ny_total, Nx_c)
        return np.hstack([left, right]) # (Ny_total, Nx_total)

    # ── 1. Ux, Uy, p lesen ───────────────────────────────────────────────────
    datalist = ('Ux', 'Uy', 'p')
    nList    = len(datalist)
    data     = np.zeros((nList, ndata))

    for i, name in enumerate(datalist):
        tmpfile = './%sdata%d' % (name, t)
        b = "sed '1,21d' %s/%d/%s | " % (path2case, t, name)
        c = "head -%d > %s"            % (ndata, tmpfile)
        try:
            subprocess.check_call(b + c, shell=True)
            data[i, :] = np.loadtxt(tmpfile)
            subprocess.check_call('rm %s' % tmpfile, shell=True)
        except:
            logger.error("couldn't load %s/%d/%s  –  ReconstructPar ausgeführt?"
                         % (path2case, t, name))
            sys.exit(1)

    Ux = _blocks_to_2d(data[0, :])   # (Ny_total, Nx_total)
    Uy = _blocks_to_2d(data[1, :])
    p  = _blocks_to_2d(data[2, :])

    # ── 2. wallShearStress lesen ──────────────────────────────────────────────
    # 'bottomwall' hat Nx_total Faces (274 gerade + 274 gebogen)
    fname = '%s/%d/wallShearStress' % (path2case, t)
    try:
        wallShearStress = _read_wall_patch_field(fname, 'bottomwall')
    except Exception as e:
        logger.error("couldn't load %s: %s" % (fname, str(e)))
        sys.exit(1)

    # ⚠️  Im geraden Bereich ist τ_w die x-Komponente ([:,0])
    #     Im gekrümmten Bereich dreht sich die Wandtangente –
    #     dort ist die Magnitude robuster:
    tau_w_straight = np.abs(wallShearStress[:Nx_s, 0])          # (Nx_s,)
    tau_w_curved   = np.sqrt(wallShearStress[Nx_s:, 0]**2 +
                             wallShearStress[Nx_s:, 1]**2)       # (Nx_c,)
    tau_w = np.concatenate([tau_w_straight, tau_w_curved])       # (Nx_total,)

    logger.info("Ux %s, Uy %s, p %s, tau_w %s"
                % (Ux.shape, Uy.shape, p.shape, tau_w.shape))
    return Ux, Uy, p, tau_w

def bl_calc(Nx, Ny, Nz, U_infty, nu, xc, xc_2d, yc, U, p, tau_w):
    """
    Returns
    -------
    Re_theta : np.array, Nx
    beta     : np.array, Nx-1
    deltaStar: np.array, Nx
    dpdx     : np.array, Nx-1
    delta99  : np.array, Nx  — BL thickness in wall-normal coordinates
    theta    : np.array, Nx  — momentum thickness
    U_max    : np.array, Nx  — edge velocity (normalised by U_infty)
    """
    # wall-normal distance d_n (geometry from params.py):
    #   straight section (i < Nx_straight): wall is flat at y=0  → d_n = yc
    #   curved  section (i >= Nx_straight): wall is arc of radius R_wall centred
    #                                  at (plane_length, -R_wall) → d_n = r - R_wall
    Nx_s = Nx_straight
    d_n = np.zeros_like(yc)
    d_n[:, :Nx_s] = yc[:, :Nx_s]
    for i in range(Nx_s, Nx):
        d_n[:, i] = np.sqrt((xc_2d[:, i] - plane_length)**2 +
                             (yc[:, i] + R_wall)**2) - R_wall

    delta99 = np.zeros(Nx)
    U_max   = np.zeros(Nx)

    for i in range(Nx):
        U_max[i] = np.max(U[np.where(d_n[:, i] < d_n[-1, i] / 2), i] / U_infty)
        if U_max[i] <= 0:
            logger.warning('U_max <= 0 at i=%d (separated), delta99 set to domain height' % i)
            delta99[i] = d_n[-1, i]
            continue
        U_tmp = U[:, i] / U_max[i]
        # scan from freestream inward; find outermost crossing of U/U_max = 0.99
        found = False
        for j in range(Ny - 2, 0, -1):
            if U_tmp[j] < 0.99:
                dU = U_tmp[j + 1] - U_tmp[j]
                if abs(dU) < 1e-10:
                    delta99[i] = d_n[j, i]
                else:
                    t = (0.99 - U_tmp[j]) / dU
                    delta99[i] = d_n[j, i] + t * (d_n[j + 1, i] - d_n[j, i])
                found = True
                break
        if not found:
            logger.warning('delta99 not found at i=%d (BL fills domain), set to domain height' % i)
            delta99[i] = d_n[-1, i]

    # integral quantities (displacement thickness, momentum thickness)
    deltaStar = np.zeros(Nx)
    theta     = np.zeros(Nx)
    for i in range(Nx):
        index = np.where(d_n[:, i] < delta99[i])
        U_U_infty = np.append(U[index, i] / U_max[i], 0.99)
        deltaStar[i] = integrate.simps(1 - U_U_infty,
                                       np.append(d_n[index, i], delta99[i]))
        theta[i]     = integrate.simps(U_U_infty * (1 - U_U_infty),
                                       np.append(d_n[index, i], delta99[i]))
    
    # Re_deltaStar = U_infty*deltaStar/nu
    Re_theta = U_infty*theta/nu
    # H12 = deltaStar/theta
    
    beta = np.zeros(Nx-1)
    # dp/dx at the wall (first cell row), using arc-length along the curved bottom wall.
    # This is physically correct for β = (δ*/τ_w)·dp/ds in a curved TBL.
    pb   = p[0, :]
    _ds  = np.sqrt(np.diff(xc)**2 + np.diff(yc[0, :])**2)  # arc length along bottom wall
    dpdx = np.diff(pb) / _ds

    # Log comparison with midline for validation
    _p_mid    = (p[int(Ny/2-1), :] + p[int(Ny/2), :]) / 2
    dpdx_mid  = np.diff(_p_mid) / _ds
    rel_diff  = np.linalg.norm(dpdx - dpdx_mid) / (np.linalg.norm(dpdx) + 1e-16)
    logger.info("[dp] wall vs midline dp/ds relative difference = %.3e" % rel_diff)

    for i in range(int(Nx-1)):
        beta[i] = np.mean(deltaStar[i]+deltaStar[i+1])/np.mean(tau_w[i]+tau_w[i+1])*dpdx[i]
    
    # msc.
    # Cf = tau_w/(1/2*U_infty**2) # incompressible
    # Re_tau = u_tau*delta99/nu

    return Re_theta, beta, deltaStar, dpdx, delta99, theta, U_max

def save_bl_txt(xc, delta99, deltaStar, theta, Re_theta, U_max, tau_w, dpdx,
                beta, U_infty, nu, iMain, path2data=D.PATH2DATA):
    """
    Write all boundary-layer quantities to a human-readable text file,
    one row per streamwise station (cell centre xc[i]).

    Quantities of length Nx   : delta99, deltaStar (δ*), theta (θ), Re_theta,
                                U_max (edge vel.), tau_w
    Quantities of length Nx-1 : dpdx, beta  (defined between station i and i+1,
                                stored on row i; last row padded with NaN)

    H12 = deltaStar / theta  is added for convenience.
    """
    Nx = len(xc)

    # pad the (Nx-1)-length arrays so every column has Nx rows
    dpdx_col = np.append(dpdx, np.nan)
    beta_col = np.append(beta, np.nan)

    with np.errstate(divide='ignore', invalid='ignore'):
        H12 = np.where(theta != 0, deltaStar / theta, np.nan)

    table = np.column_stack([
        np.arange(Nx),   # i
        xc,              # streamwise coordinate of cell centre
        delta99,
        deltaStar,
        theta,
        H12,
        Re_theta,
        U_max,           # edge velocity normalised by U_infty
        tau_w,
        dpdx_col,
        beta_col,
    ])

    header = (
        "Boundary-layer quantities (per streamwise station)\n"
        "U_infty = %g , nu = %g , iMain = %d\n"
        "dpdx and beta are defined between station i and i+1 (last row = NaN)\n"
        "%6s %14s %14s %14s %14s %14s %14s %14s %14s %14s %14s" % (
            U_infty, nu, iMain,
            "i", "xc", "delta99", "deltaStar", "theta", "H12",
            "Re_theta", "U_max/Uinf", "tau_w", "dpdx", "beta",
        )
    )

    fmt = ["%6d"] + ["%14.6e"] * (table.shape[1] - 1)
    fileName = path2data + "/bl_quantities_%02d.txt" % iMain
    np.savetxt(fileName, table, fmt=fmt, header=header)
    logger.info("save boundary-layer quantities as %s" % fileName)
    return fileName

def beta_target(x):
    return beta_target_val * np.ones(len(x))

def beta_target_(x):
    from scipy.io import loadmat
    n = len(x)
    Lx = x[-1]*0.95 # bug
    path2file = "/scratch/morita/OpenFOAM/morita-7/MATLAB/naca0012.mat"
    naca0012 = loadmat(path2file)["top4n12"]
    xa = naca0012["xa"].reshape(-1)
    beta = naca0012["beta"].reshape(-1)
    xa = [v[0][0] for v in xa]#[7:]
    beta=[v[0][0] for v in beta]#[7:]
    
    # start = xa[0]
    # xa -= start
    Lwing = xa[-1]
    xa /= Lwing
    
    f = interpolate.interp1d(xa, beta, kind="quadratic")
    beta_t=np.zeros(n)
    for i in range(n):
        if x[i]/Lx<xa[0]:
            beta_t[i]=beta[0]
        elif x[i]/Lx>xa[-1]:
            beta_t[i]=beta[-1]
        else:
            beta_t[i]=f(x[i]/Lx)
    return beta_t

def calc_obj(x, beta, in_exc, out_exc):
    """
    Parameters
    ----------
    x : np.array, Nx+1
    beta : np.array, Nx-1
        output of calc_beta
    beta_t : float
    in_exc : float
    out_exc : float

    Returns
    -------
    obj : np.array, scalar
        objective (2-norm of [beta-beta_t]), to be minimized
    """
    
    logger.debug("################### calc objective ####################")
    Nx = len(x) - 1
    beta_eval = beta[int(in_exc*Nx):-int(out_exc*Nx)+1]
    beta_t    = beta_target(x[int(in_exc*Nx)+1:-int(out_exc*Nx)])
    # Normalise by sqrt(N_eval) → RMS instead of accumulated L2 norm.
    # This makes the objective comparable across domain sizes.
    N_eval = len(beta_eval)
    obj = np.linalg.norm(beta_eval - beta_t) / np.sqrt(N_eval)
    return obj

def save_beta_fig(iMain, x, beta, delta99_in, in_exc, out_exc, obj,
                  betaMin=None, betaMax=None, path2figs=D.PATH2FIGS):
    """
    Parameters
    ----------
    global
    saveFigPath
    
    Note: ylim can be modified
    """
    Nx = len(x)-1
    
    plt.figure()
    beta_t = beta_target(x[1:-1])
    #plt.plot(x[1:-1]/delta99_in, beta_t, "r:")
    #beta_t = beta_target(x[int(in_exc*Nx)+1:-int(out_exc*Nx)])
    plt.plot(x[int(in_exc*Nx)+1:-int(out_exc*Nx)]/delta99_in, beta_t[int(in_exc*Nx):-int(out_exc*Nx)+1], "k--", label=r'Target distribution')
    plt.plot(x[1:-1]/delta99_in, beta, 'b-', label='Result of the optimization')
    plt.axvspan(x[0], x[int(in_exc*Nx)]/delta99_in, color='gray', alpha=0.4)
    plt.axvspan(x[-int(out_exc*Nx)]/delta99_in, x[-1]/delta99_in, color='gray', alpha=0.4)
    
    xmin = x[0]/delta99_in
    xmax = x[-1]/delta99_in
    ymin = betaMin if betaMin is not None else np.min(beta_t)-abs(np.min(beta_t))*0.2
    ymax = betaMax if betaMax is not None else np.max(beta_t)+abs(np.max(beta_t))*0.2
    if ymin==ymax:
        ymin -= 0.1
        ymax += 0.1
    #plt.vlines(x[int(Nx*in_exc)]/delta99_in,ymin,ymax,'k',linestyles='dashdot')
    #plt.vlines(x[-int(Nx*out_exc)-1]/delta99_in,ymin,ymax,'k',linestyles='dashdot')
    plt.xlabel(r'$x/\delta_{99}^{\rm in}$',fontsize=18)
    plt.ylabel(r'$\beta$',fontsize=18)
    plt.xlim(xmin,xmax)
    plt.ylim(ymin,ymax)
    plt.grid(alpha=0.4)
    plt.tick_params(labelsize=17)
    plt.legend(ncol=1, fontsize=14)
    #plt.ticklabel_format(style='sci', axis='y', scilimits=(2,-2))
    #plt.title(r'$i = %d, \mathcal{R}_i = %f$' % (iMain,obj))
    fig = plt.gcf()
    DPI = fig.get_dpi()
    fig.set_size_inches(800/float(DPI),400/float(DPI))
    saveFileName = "/beta_%02d" % iMain
    plt.savefig(path2figs + saveFileName + ".pdf",bbox_inches="tight")
    logger.info("save beta_figure as %s%s.pdf" % (path2figs, saveFileName))
    
def save_data(Re_theta, beta, deltaStar, dpdx, tau_w, U, delta99, iMain):
    """
    Parameters
    ----------
    global
    D.PATH2DATA
    """
    fileName = D.PATH2DATA + "/Re_theta%02d.npy" % iMain
    np.save(fileName, Re_theta)
    logger.info("save Re_theta as %s" % fileName)
    
    fileName = D.PATH2DATA + "/beta%02d.npy" % iMain
    np.save(fileName, beta)
    logger.info("save beta as %s" % fileName)
    
    fileName = D.PATH2DATA + "/deltaStar%02d.npy" % iMain
    np.save(fileName, deltaStar)
    logger.info("save deltaStar as %s" % fileName)
    
    fileName = D.PATH2DATA + "/dpdx%02d.npy" % iMain
    np.save(fileName, dpdx)
    logger.info("save dpdx as %s" % fileName)
    
    fileName = D.PATH2DATA + "/tau_w%02d.npy" % iMain
    np.save(fileName, tau_w)
    logger.info("save tau_w as %s" % fileName)
    
    fileName = D.PATH2DATA + "/U%02d.npy" % iMain
    np.save(fileName, U)
    logger.info("save U as %s" % fileName)
    
    fileName = D.PATH2DATA + "/delta99_%02d.npy" % iMain
    np.save(fileName, delta99)
    logger.info("save delta99 as %s" % fileName)
    
def save_Ucontour(x_delta, y_delta, xc_delta, yc_delta, U, delta99_delta, iMain, in_exc, \
                  out_exc, q, ymax=np.max(gpOpt_TBL.qBound), path2figs=D.PATH2FIGS):
    # plt.rcParams['font.size'] = 15
    nPar=np.size(q)
    Nx = np.size(x_delta)
    Ny = np.shape(yc_delta)[0]
    
    xmax = x_delta[-1]
#    X, Y = np.meshgrid(xc,yc) # NY*NX
    X = np.outer(np.ones(Ny),xc_delta)
    Y = yc_delta
    
    fig = plt.figure()
    ax = fig.add_subplot(111)
    im = ax.contourf(X,Y,U, levels=np.linspace(0,1,41),cmap='jet',extend='both')
    for c in im.collections: # delete lines between contour colors.
        c.set_edgecolor("face")
    plt.plot(xc_delta,delta99_delta, "k")
    plt.plot(x_delta,y_delta[-1,:],"k") # the top wall
    for i in range(nPar):
        plt.plot(x_delta[-1]*(1-1/nPar*i),q[i],"ro", markersize=8)
    plt.vlines([x_delta[int(Nx*in_exc)], x_delta[-int(Nx*out_exc)-1]], 0, ymax, \
               'k',linestyles='dashdot')
    # plt.plot(x_delta, y_delta[Ny//2], "k--") #middle line
#    ax.set_aspect(3)
    # create an axes on the right side of ax. The width of cax will be 5%
    # of ax and the padding between cax and ax will be fixed at 0.05 inch.
    divider = make_axes_locatable(ax)
    cax = divider.append_axes("right", size="2%", pad=0.1)
#    cax = divider.new_horizontal(size="2%", pad=0.05)
#    fig.add_axes(cax)
    clb = plt.colorbar(im,cax=cax,ticks=[0, 0.2, 0.4, 0.6, 0.8, 1])
    clb.set_label(r"$U/U_e^{\rm in}$")
    ax.set_xlim(0,xmax)
    ax.set_ylim(0,ymax)
    ax.set_xlabel(r"$x/ \delta_{99}^{\rm in}$")
    ax.set_ylabel(r"$y/ \delta_{99}^{\rm in}$")
    saveFileName = "/U_%02d" % iMain
    plt.savefig(path2figs + saveFileName + ".pdf", bbox_inches="tight")
    logger.info("save U figure as %s%s.pdf" % (path2figs, saveFileName))

def main(in_exc, out_exc, iMain, U_infty, delta99_in, Nx, Ny, Nz, t, q):
    #1. load data
    nu = getNu(D.PATH2OFCASE)
    xc, xc_2d, yc, x, y = load_grid(D.PATH2OFCASE, Nx_s=Nx_straight, Nx_c=Nx_curved, Ny_bot=D.Ny_bot, Ny_top=D.Ny_top, Nz=1)
    U, V, p, tau_w = load_data(t, D.PATH2OFCASE, Nx_s=Nx_straight, Nx_c=Nx_curved, Ny_bot=D.Ny_bot, Ny_top=D.Ny_top, Nz=1)
    
    #2. calc
    Re_theta, beta, deltaStar, dpdx, delta99, theta, U_max = \
        bl_calc(Nx, Ny, Nz, U_infty, nu, xc, xc_2d, yc, U, p, tau_w)

    #2b. write boundary-layer quantities to a readable text file
    save_bl_txt(xc, delta99, deltaStar, theta, Re_theta, U_max, tau_w, dpdx,
                beta, U_infty, nu, iMain)

    #3. assess objective R
    obj = calc_obj(x, beta, in_exc, out_exc)
    logger.info("objective = %g" % obj)
    
    #4. save data as .npy
   # save_data(Re_theta, beta, deltaStar, dpdx, tau_w, U, delta99, iMain)

    #6. save beta & U contour
   # save_beta_fig(iMain, x, beta, delta99_in, in_exc, out_exc, obj)
    #save_Ucontour(x/delta99_in, y/delta99_in, xc/delta99_in, yc/delta99_in, U, delta99/delta99_in, \
   #               iMain, in_exc, out_exc, q, ymax=D.Ly/D.delta99_in)
    
    return obj
