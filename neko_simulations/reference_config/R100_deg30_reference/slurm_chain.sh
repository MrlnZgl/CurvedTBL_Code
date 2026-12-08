#!/bin/bash -l

###########################################################
#SBATCH -t 01:00:00
#SBATCH --nodes=5
#SBATCH --ntasks-per-node=72
#SBATCH -n 360

#SBATCH -J R100_deg30_example

###########################################################
#SBATCH --exclusive

# #SBATCH --mail-user=marlene.ziegler@fau.de
# #SBATCH --mail-type=ALL

#SBATCH -e error_file_%j.out
#SBATCH -o output_file_%j.out

###########################################################
export SLURM_CPU_BIND="map_cpu:$(seq -s ',' 0 1 71)"

###########################################################
ml purge
ml gcc/11.5.0 openmpi/4.1.3-gcc11.5.0 mkl/2023.2.0 python/3.13-miniforge

source /home/hpc/iwst/iwst128h/.bashrc
source /home/hpc/iwst/iwst128h/loadspnekofritz
###########################################################
# timestamp BEFORE the run so chain_restart.sh can verify a fresh checkpoint
JOB_START=$(date +%s)

mpirun -np $SLURM_NTASKS ./neko TBL_ZPG.case > log_ref_final 2>&1

NEKO_RC=$?

###########################################################
# Automated restart: if the simulation has not reached end_time, build the
# next self-contained restart dir and resubmit. Stops automatically when done,
# on a crash with no new checkpoint, at MAX_RESTARTS, or if a file named
# STOP_CHAIN exists in the chain root. See chain_restart.sh for details.
# comment out next line if you dont want restart
bash ./chain_restart_field.sh "$NEKO_RC" "$JOB_START"