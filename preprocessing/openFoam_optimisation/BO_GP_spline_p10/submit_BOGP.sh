#!/bin/bash -l

###########################################################
#SBATCH -t 02:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=72
#SBATCH -n 72

#SBATCH -J BOGP_R100_30_p10

###########################################################
#SBATCH --exclusive

# #SBATCH --mail-user=marlene.ziegler@fau.de
# #SBATCH --mail-type=ALL

#SBATCH -e error_file_%j.e
#SBATCH -o output_file_%j.o

###########################################################

export SLURM_CPU_BIND="map_cpu:$(seq -s ',' 0 1 71)"
# Load required modules
ml purge
module load gcc/11.5.0 openmpi/4.1.8-gcc11.5.0 openfoam/13 python/3.13-miniforge

# Source Conda base and activate your environment
#source /home/woody/iwst/iwst121h/software/private/conda
conda activate /home/hpc/iwst/iwst128h/.conda/envs/venv_OF_opti

# Move to your project directory
#cd /home/vault/iwst/iwst121h/2D_Channel_flow/flat_boundary/BO_GP_Slip_increased_parameters

# Run the BO_GP optimization
python driver_BOGP.py

# Make backup to cluster vault
#chmod +x backup_copy.sh
#./backup_copy.sh
