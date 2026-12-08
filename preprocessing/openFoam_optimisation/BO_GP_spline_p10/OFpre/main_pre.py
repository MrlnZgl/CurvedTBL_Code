#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
OFpre/main_pre.py
called from driver_BOGP.py

write new geometry to "path2case"/system/yTopParams.in
"""
# %% import libraries
import numpy as np
import sys

# %% logging
import logging
# # create logger
logger = logging.getLogger("OFpre/main_pre.py")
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

# %% funcs
def write_yTopParams_old(Nx,Ny,Lx,Ly,theta,U_infty,t,path2case):
    """
    Parameters
    ----------
    theta : float64, size=(nPar,)
    
    write theta, Nx, NxHalf, Ny, NyHalf, Lx, LxHalf, Ly, LyHalf, dt, tEnd
        to "path2case"/system/yTopParams.in
    """
    nPar=np.size(theta)
    dx=Lx/Nx
    dt=dx/U_infty
    try:
        scf = open('%s/system/yTopParams.in' % path2case,'w')
        for i,param in enumerate(theta):
            scf.write('theta%d %g;\n' % (i+1,param)) # start from theta1
        scf.write("Nx %d;\n" % Nx)
        scf.write("NxHalf %d;\n" % (Nx//2))
        scf.write("Ny %d;\n" % Ny)
        scf.write("NyHalf %d;\n" % (Ny//2))
        scf.write("Lx %f;\n" % Lx)
        for i in range(1,nPar):
            scf.write("Lx%d %f;\n" % (i+1,Lx-Lx/nPar*i))
        scf.write("Ly %f;\n" % Ly)
        scf.write("LyHalf %f;\n" % (Ly/2))
        scf.write("dt %f;\n" % dt)
        scf.write("tEnd %d;\n" % t)
    except:
        logger.error("couldn't write to %s/system/yTopParams.in" % path2case)
        sys.exit(1)
    scf.close()
    logger.info('write new sample to: %s/system/yTopParams.in' % path2case)

def write_yTopParams(Nx, Ny, Lx, Ly, theta, U_infty, t, path2case):

    nPar = np.size(theta)
    dt = 0.2
    from params import LX_CP, LY_HALF, Ny_bot, Ny_top, \
        plane_length, R_wall, Nx_straight, Nx_curved, _alpha, \
        tail_length, Nx_tail, tail_expansion

    assert len(LX_CP) == nPar, \
        "LX_CP must have %d entries (= nPar)" % nPar

    # ------------------------------------------------------------------
    # Geometry constants (arc centred at (plane_length, -R_wall))
    #   s_i   = LX_CP[i] - plane_length   arc length along wall
    #   ang_i = s_i / R_wall              angle on arc
    #   r_i   = R_wall + theta[i]         radius of spline point
    #   X_i   = cx + r_i * sin(ang_i)
    #   Y_i   = cy + r_i * cos(ang_i)
    # plane_length, R_wall, Nx_straight, Nx_curved come from params.py so that
    # changing the straight-section length there propagates here automatically.
    # ------------------------------------------------------------------
    alpha        = _alpha                  # total arc angle (single source: params._alpha)
    alpha_half   = alpha / 2.0
    cx, cy       = plane_length, -R_wall

    # ── spline control points (parametric top boundary) ──────────────
    # theta[i] is the wall-normal height of the top wall above the bottom wall,
    # everywhere (theta = Ly  =>  constant cross-section / ZPG):
    #   curved arc (s > 0):   radial offset r = R_wall + theta about the centre
    #   straight inlet / onset (s <= 0): flat wall, so X is fixed and Y = theta
    # The two branches agree at the onset (s = 0 -> X = plane_length, Y = theta),
    # so the mapping is continuous where the straight and curved splines meet.
    splineX = np.zeros(nPar)
    splineY = np.zeros(nPar)
    for i in range(nPar):
        s = LX_CP[i] - plane_length
        if s <= 0.0:                       # straight inlet section (and onset)
            splineX[i] = LX_CP[i]
            splineY[i] = theta[i]
        else:                              # curved arc
            ang = s / R_wall
            r   = R_wall + theta[i]
            splineX[i] = cx + r * np.sin(ang)
            splineY[i] = cy + r * np.cos(ang)

    # ── outlet vertex coordinates (depend on Ly and LY_HALF) ─────────
    r_lower = R_wall + LY_HALF
    r_top   = R_wall + Ly
    outletWallX  = cx + R_wall * np.sin(alpha)        # wall vertex (r = R_wall)
    outletWallY  = cy + R_wall * np.cos(alpha)
    outletLowerX = cx + r_lower * np.sin(alpha)
    outletLowerY = cy + r_lower * np.cos(alpha)
    outletTopX   = cx + r_top   * np.sin(alpha)
    outletTopY   = cy + r_top   * np.cos(alpha)

    # ── arc midpoints (angle alpha/2) for the wall and the LY_HALF edge ──
    arcWallX  = cx + R_wall * np.sin(alpha_half)
    arcWallY  = cy + R_wall * np.cos(alpha_half)
    arcLowerX = cx + r_lower * np.sin(alpha_half)
    arcLowerY = cy + r_lower * np.cos(alpha_half)

    # ── straight tail vertices ───────────────────────────────────────
    # The tail extends the three outlet vertices by tail_length along the
    # arc-outlet tangent (= outflow direction):  shat = (cos alpha, -sin alpha).
    # This keeps the bottom wall slope-continuous and the cross-section constant
    # (= a straight rectangular duct of height Ly aligned with the outflow).
    shatX =  np.cos(alpha)
    shatY = -np.sin(alpha)
    tailWallX  = outletWallX  + tail_length * shatX
    tailWallY  = outletWallY  + tail_length * shatY
    tailLowerX = outletLowerX + tail_length * shatX
    tailLowerY = outletLowerY + tail_length * shatY
    tailTopX   = outletTopX   + tail_length * shatX
    tailTopY   = outletTopY   + tail_length * shatY

    try:
        scf = open('%s/system/yTopParams.in' % path2case, 'w')

        # theta2 .. theta(nPar+1)
        for i, param in enumerate(theta):
            scf.write('theta%d %g;\n' % (i+2, param))

        scf.write("Nx %d;\n"     % Nx)
        scf.write("NxHalf %d;\n" % (Nx // 2))
        scf.write("NxStraight %d;\n" % Nx_straight)
        scf.write("NxCurved %d;\n"   % Nx_curved)
        scf.write("NxTail %d;\n"        % Nx_tail)
        scf.write("tailExpansion %f;\n" % tail_expansion)
        scf.write("Ny %d;\n"     % Ny)
        scf.write("NyHalf %d;\n" % (Ny // 2))
        scf.write("NyBot %d;\n"  % Ny_bot)
        scf.write("NyTop %d;\n"  % Ny_top)
        scf.write("planeLength %f;\n" % plane_length)
        scf.write("Lx %f;\n"     % Lx)

        for i in range(nPar):
            scf.write("Lx%d %f;\n" % (i+2, LX_CP[i]))

        # spline control points (top boundary)
        for i in range(nPar):
            scf.write("splineX%d %f;\n" % (i+2, splineX[i]))
            scf.write("splineY%d %f;\n" % (i+2, splineY[i]))

        scf.write("Ly %f;\n"          % Ly)
        scf.write("LyHalf %f;\n"      % LY_HALF)

        # outlet vertices and arc midpoints (used directly in blockMeshDict)
        scf.write("outletWallX %f;\n"  % outletWallX)
        scf.write("outletWallY %f;\n"  % outletWallY)
        scf.write("outletLowerX %f;\n" % outletLowerX)
        scf.write("outletLowerY %f;\n" % outletLowerY)
        scf.write("outletTopX %f;\n"   % outletTopX)
        scf.write("outletTopY %f;\n"   % outletTopY)
        scf.write("arcWallX %f;\n"     % arcWallX)
        scf.write("arcWallY %f;\n"     % arcWallY)
        scf.write("arcLowerX %f;\n"    % arcLowerX)
        scf.write("arcLowerY %f;\n"    % arcLowerY)

        # straight tail vertices (end of the recovery section / new outflow)
        scf.write("tailWallX %f;\n"    % tailWallX)
        scf.write("tailWallY %f;\n"    % tailWallY)
        scf.write("tailLowerX %f;\n"   % tailLowerX)
        scf.write("tailLowerY %f;\n"   % tailLowerY)
        scf.write("tailTopX %f;\n"     % tailTopX)
        scf.write("tailTopY %f;\n"     % tailTopY)

        scf.write("dt %f;\n"     % dt)
        scf.write("tEnd %d;\n"   % t)

    except:
        logger.error("couldn't write to %s/system/yTopParams.in" % path2case)
        sys.exit(1)

    scf.close()
    logger.info('write new sample to: %s/system/yTopParams.in' % path2case)


def write_IC_files(path2case, Ny_bot, Ny_top):
    """Generate k/omega/U_IC_new with exactly Ny_bot+Ny_top wall-normal entries.

    Reads *_IC_base (permanent full-resolution reference, 111 entries) and
    clips or pads to the requested Ny = Ny_bot + Ny_top.  Padding repeats the
    last (freestream-constant) entry so the outer region stays uniform.
    Changing Ly (and hence Ny_top) in params.py is the only manual step needed.
    """
    import os
    Ny = Ny_bot + Ny_top
    base_dir = os.path.join(path2case, '0')

    pairs = [
        ('k_IC_base',     'k_IC_new'),
        ('omega_IC_base', 'omega_IC_new'),
        ('U_IC_base',     'U_IC_new'),
    ]
    for base_name, out_name in pairs:
        base_path = os.path.join(base_dir, base_name)
        out_path  = os.path.join(base_dir, out_name)

        with open(base_path, 'r') as f:
            lines = f.readlines()

        header, data, in_data = [], [], False
        for line in lines:
            s = line.strip()
            if s == '(':
                header.append(line)
                in_data = True
            elif s == ');':
                in_data = False
            elif in_data:
                data.append(s)
            else:
                header.append(line)

        freestream = data[-1]
        if Ny <= len(data):
            out_data = data[:Ny]
        else:
            out_data = data + [freestream] * (Ny - len(data))

        with open(out_path, 'w') as f:
            f.writelines(header)
            for entry in out_data:
                f.write('    ' + entry + '\n')
            f.write(');\n')

    logger.info('wrote IC files for Ny_bot=%d, Ny_top=%d (Ny=%d) in %s'
                % (Ny_bot, Ny_top, Ny, path2case))