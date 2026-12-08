#!/bin/bash -l

#SBATCH -t 00:20:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=72
#SBATCH -n 72
#SBATCH --exclusive
#SBATCH -J warmstart_tail

#SBATCH -e error_warmstart_tail_%j.e
#SBATCH -o output_warmstart_tail_%j.o

export SLURM_CPU_BIND="map_cpu:$(seq -s ',' 0 1 71)"

ml purge
module load gcc/11.5.0 openmpi/4.1.8-gcc11.5.0 openfoam/13 python/3.13-miniforge
conda activate /home/hpc/iwst/iwst128h/.conda/envs/venv_OF_opti

python warmstart_tail.py
