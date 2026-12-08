#!/usr/bin/env python3
"""
Re-run post-processing on all stored CFD iterations using the corrected
objective function (wall pressure for dp/dx, RMS-normalised objective).

Run from the case root:
    python3 repost_stored.py

Output: gpOptim/workDir/gpList_repost.dat
        data/  and figs/  are overwritten in-place (same as normal run)

After verifying the new gpList_repost.dat looks sensible, rename it to
gpList.dat and set iStart = <last iteration + 1> in params.py.
"""
import os
import shutil
import pathlib
import numpy as np

# ── paths ────────────────────────────────────────────────────────────────────
current_dir   = str(pathlib.Path(__file__).resolve().parent)
PATH2BUP      = current_dir + "/storage/current"
PATH2OFCASE   = current_dir + "/OFcase"
PATH2GPLIST   = current_dir + "/gpOptim/workDir/gpList.dat"
OUT_GPLIST    = current_dir + "/gpOptim/workDir/gpList_repost.dat"

# ── settings (must match params.py) ─────────────────────────────────────────
from params import iStart, in_exc, out_exc, U_infty, delta99_in, \
                   Nx, Ny, Ny_bot, Ny_top, Nz, tEnd, Lx, Ly
import driver_BOGP as D  # sets D.PATH2OFCASE etc.

from OFpost import main_post

# Read the old gpList to get the parameter vectors (q values per iteration)
old_data = []
with open(PATH2GPLIST) as f:
    for line in f:
        if line.startswith('#') or not line.strip():
            continue
        vals = list(map(float, line.split()))
        iteration = int(vals[0])
        q_vals    = np.array(vals[1:-1])   # parameter values
        old_obj   = vals[-1]               # old (wrong) objective
        old_data.append((iteration, q_vals, old_obj))

print("Found %d stored iterations to re-evaluate." % len(old_data))

results = []
for (iteration, q_vals, old_obj) in old_data:
    stored_path = "%s/%d" % (PATH2BUP, iteration)
    if not os.path.isdir(stored_path):
        print("  [SKIP] iter %d — storage folder not found: %s" % (iteration, stored_path))
        continue

    print("\n=== Re-running post for iteration %d ===" % iteration)

    # Temporarily replace OFcase/{0,tEnd,constant} with the stored data
    for subfolder in ['0', str(tEnd), 'constant']:
        src = "%s/%s" % (stored_path, subfolder)
        dst = "%s/%s" % (PATH2OFCASE,  subfolder)
        if not os.path.isdir(src):
            print("  [WARN] %s not found, skipping subfolder" % src)
            continue
        if os.path.isdir(dst):
            shutil.rmtree(dst)
        shutil.copytree(src, dst)

    try:
        obj_new = main_post.main(
            in_exc, out_exc, iteration, U_infty, delta99_in,
            Nx, Ny, Nz, tEnd, q_vals)
        print("  iter %d: old obj = %.4f  →  new obj = %.4f" % (iteration, old_obj, obj_new))
        results.append((iteration, q_vals, obj_new))
    except Exception as e:
        print("  [ERROR] iter %d failed: %s" % (iteration, str(e)))
        results.append((iteration, q_vals, old_obj))   # keep old value on failure

# ── write new gpList ─────────────────────────────────────────────────────────
nPar = len(results[0][1]) if results else 0
header_params = '\t'.join(['p%d' % (i+1) for i in range(nPar)])
with open(OUT_GPLIST, 'w') as f:
    f.write('#List of GP samples (re-processed with wall pressure + RMS normalisation)\n')
    f.write('#iter\t%s\tresponse\n' % header_params)
    for (iteration, q_vals, obj) in results:
        q_str = '\t'.join(['%.15g' % v for v in q_vals])
        f.write('%d\t%s\t%.15g\n' % (iteration, q_str, obj))

print("\nWrote corrected GP list to: %s" % OUT_GPLIST)
print("Inspect it, then:")
print("  cp %s %s" % (OUT_GPLIST, PATH2GPLIST))
print("  # and set iStart = %d in params.py to continue" % (len(results) + 1))
