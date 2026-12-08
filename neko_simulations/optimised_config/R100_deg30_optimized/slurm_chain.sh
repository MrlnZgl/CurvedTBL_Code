#!/bin/bash -l

###########################################################
#SBATCH -t 01:00:00
#SBATCH --nodes=5
#SBATCH --ntasks-per-node=72
#SBATCH -n 360

#SBATCH -J R100_deg30_p7_restart8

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

source /home/hpc/b300dc/b300dc14/.Fritzbashrc
source /home/hpc/b300dc/b300dc14/loadspneko_fritz

export LD_LIBRARY_PATH=/home/hpc/b300dc/b300dc14/json-fortran_fritz/b/lib64:$LD_LIBRARY_PATH
###########################################################
# timestamp BEFORE the run so chain_restart.sh can verify a fresh checkpoint
JOB_START=$(date +%s)

mpirun -np $SLURM_NTASKS ./neko TBL_ZPG.case > log_opt_hsmg 2>&1

NEKO_RC=$?

###########################################################
# Automated restart: if the simulation has not reached end_time, build the
# next self-contained restart dir and resubmit. Stops automatically when done,
# on a crash with no new checkpoint, at MAX_RESTARTS, or if a file named
# STOP_CHAIN exists in the chain root. See chain_restart.sh for details.
bash ./chain_restart_field.sh "$NEKO_RC" "$JOB_START"