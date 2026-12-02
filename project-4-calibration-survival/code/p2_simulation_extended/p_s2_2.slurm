#!/bin/bash --login
#SBATCH -p serial
#SBATCH -t 24:00:00
#SBATCH -a 1-1024

module purge
module load apps/gcc/R/4.4.2

echo "Running: idx = ${SLURM_ARRAY_TASK_ID}"

Rscript p_s2_2_run_simulation_small_sample.R ${SLURM_ARRAY_TASK_ID} > p_s2_2_run_simulation_small_sample.${SLURM_ARRAY_TASK_ID}.out