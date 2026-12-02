#!/bin/bash --login
#SBATCH -p serial
#SBATCH -t 24:00:00
#SBATCH -a 1-48

module purge
module load apps/gcc/R/4.4.2

echo "Running: idx = ${SLURM_ARRAY_TASK_ID}"

Rscript p_s1_1_simulate_development_data.R ${SLURM_ARRAY_TASK_ID} > p_s1_1_simulate_development_data.${SLURM_ARRAY_TASK_ID}.out