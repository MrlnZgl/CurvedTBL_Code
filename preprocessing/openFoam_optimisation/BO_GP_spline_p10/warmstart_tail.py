#!/usr/bin/env python3
"""
Warm-start this 10-D BO-GP run from the converged p8_withTail (8-D) results.

The curved-arc part of the parametrization (theta2..theta9, same control-point
positions LX_CP and bounds) is IDENTICAL to ../BO_GP_TBL_R100_deg30_p8_withTail,
so those 8 thetas keep their geometric meaning here.  This case adds two
parameters -- theta10 (onset vertex height) and theta11 (a straight-edge point)
-- which the p8 designs don't have; they are padded to the neutral ZPG height Ly
below, which reproduces the exact flat-top wall the p8 designs were evaluated on.
The source already has the straight recovery tail, so the mesh matches closely;
the objective f(theta) is nonetheless RE-EVALUATED on this case (the two extra
DOF and any geometry change make the stored responses non-transferable), but the
DESIGNS (the good-region theta) seed the GP.

It:
  1. reads the N_REUSE best distinct samples from the p8_withTail gpList.dat
     (lowest objective; capped/diverged rows with obj >= OBJ_VALID_MAX skipped),
  2. re-runs the full CFD for each on THIS OFcase,
  3. writes the recomputed (theta, obj) rows to this case's gpList.dat and
     stores the fields under storage/current/<iter>.

After it finishes, set in params.py (the values are printed at the end):
    iStart  = <number of samples written + 1>
    nGPinit = <number of samples written>
then launch:  sbatch submit_BOGP.sh

Run via SLURM:  sbatch submit_warmstart_tail.sh   (must run on a compute node;
the 72-rank mpirun fails on the login node).
"""
import subprocess, os, shutil, logging, pathlib
import numpy as np

# ── warm-start design knobs ─────────────────────────────────────────────────
P8_GPLIST     = "../BO_GP_TBL_R100_deg30_p8_withTail/gpOptim/workDir/gpList.dat"
N_REUSE       = 12                         # best distinct p8_withTail samples to re-evaluate
OBJ_VALID_MAX = 4.9                        # ignore capped/diverged rows (obj ~5)

logging.basicConfig(
    level=logging.INFO,
    format='%(name)s - %(levelname)s - %(message)s',
    handlers=[logging.StreamHandler(), logging.FileHandler("warmstart_tail.log")],
)
logger = logging.getLogger("warmstart_tail")

current_dir = str(pathlib.Path(__file__).resolve().parent)
PATH2OFCASE = current_dir + "/OFcase"
PATH2GPLIST = current_dir + "/gpOptim/workDir/gpList.dat"

from params import (U_infty, delta99_in, Nx, Ny, Ny_bot, Ny_top, Nz,
                    tEnd, Lx, Ly, nProcessors, in_exc, out_exc, qBound)
import driver_BOGP as D
from OFpre import main_pre
from OFpost import main_post

# ── (re)initialise this case's gpList.dat with just the header ──────────────
# The warm-start rebuilds the seed from scratch, so the list must be empty of
# data rows first (otherwise rows would be appended to the no-tail copy).
# Header columns follow the CURRENT parametrization (nPar = len(qBound)), which
# is 10-D here (theta2..theta11): the source p8 run is 8-D and gets padded below.
nPar = len(qBound)
GPLIST_HEADER = ('#List of GP samples." \n#iter\t'
                 + '\t'.join('p%d' % (i + 1) for i in range(nPar))
                 + '\tresponse\n')
with open(PATH2GPLIST, 'w') as f:
    f.write(GPLIST_HEADER)
logger.info("reset gpList.dat to header only")

# ── read best distinct no-tail p8 samples (already 8-D) ─────────────────────
def read_p8_best(path, n):
    rows = []
    with open(path) as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            v = list(map(float, line.split()))
            theta8, obj = np.array(v[1:9]), v[9]   # cols: iter p1..p8 response
            if obj < OBJ_VALID_MAX:
                rows.append((obj, theta8))
    rows.sort(key=lambda r: r[0])
    # de-duplicate near-identical theta vectors
    uniq = []
    for obj, th in rows:
        if all(np.linalg.norm(th - u[1]) > 1e-3 for u in uniq):
            uniq.append((obj, th))
        if len(uniq) >= n:
            break
    return uniq

best = read_p8_best(os.path.join(current_dir, P8_GPLIST), N_REUSE)
logger.info("read %d distinct best no-tail samples (best no-tail obj = %.4f)"
            % (len(best), best[0][0]))

# pad each reused 8-D design (theta2..theta9) up to the current nPar with the new
# straight/onset parameters (theta10 = onset vertex, theta11 = straight-edge
# point) set to the neutral ZPG height Ly.  theta = Ly there reproduces the EXACT
# flat-top wall those designs were evaluated on in the no-tail p8 run, so the
# curved-region knowledge transfers cleanly while the two new dims start neutral.
n_new = nPar - 8
if n_new < 0:
    raise ValueError("nPar (%d) < 8: source p8 designs have more params than this case" % nPar)
pad = np.full(n_new, float(Ly))
best = [(obj, np.concatenate([th, pad])) for obj, th in best]

# clip every theta into its admissible band (safety against diverged CFD)
lo = np.array([b[0] for b in qBound]); hi = np.array([b[1] for b in qBound])
samples = [np.clip(th, lo, hi) for _, th in best]
logger.info("total warm-start samples to run: %d (padded %d -> %d dims, new dims = Ly = %g)"
            % (len(samples), 8, nPar, Ly))


def run_one(iteration, theta):
    logger.info("=== iter %d | theta = %s ===" % (iteration, np.array2string(theta, precision=3)))
    main_pre.write_yTopParams(Nx, Ny, Lx, Ly, theta, U_infty, tEnd, PATH2OFCASE)

    os.chdir(PATH2OFCASE)
    for cmd in ["rm -rf processor*", "rm -rf postProcessing",
                "rm -rf constant/polyMesh", "rm -rf %d" % tEnd]:
        subprocess.call(cmd, shell=True)
    subprocess.check_call("blockMesh",                                  shell=True)
    subprocess.check_call("decomposePar",                               shell=True)
    subprocess.check_call("bash OFrun.sh %d" % nProcessors,             shell=True)
    subprocess.check_call("reconstructPar -latestTime",                 shell=True)
    subprocess.check_call("postProcess -func writeCellCentres -time 0", shell=True)

    os.chdir(current_dir)
    obj = main_post.main(in_exc, out_exc, iteration, U_infty, delta99_in,
                         Nx, Ny, Nz, tEnd, theta)

    with open(PATH2GPLIST, 'a') as f:
        q_str = '\t'.join(['%.15g' % v for v in theta])
        f.write('%d\t%s\t%.15g\n' % (iteration, q_str, obj))

    stored = "%s/storage/current/%d" % (current_dir, iteration)
    os.makedirs(stored, exist_ok=True)
    for sub in ['0', str(tEnd), 'constant']:
        src = "%s/%s" % (PATH2OFCASE, sub); dst = "%s/%s" % (stored, sub)
        if os.path.isdir(src):
            if os.path.isdir(dst): shutil.rmtree(dst)
            shutil.copytree(src, dst)
    logger.info("iter %d done: obj = %.6f" % (iteration, obj))
    return obj


for i, theta in enumerate(samples, start=1):
    run_one(i, theta)

n = len(samples)
logger.info("Warm-start complete: %d samples written." % n)
logger.info("Now set in params.py:  iStart = %d  and  nGPinit = %d, then run submit_BOGP.sh"
            % (n + 1, n))
