#!/bin/bash --login
#SBATCH -p multicore
#SBATCH -t 24:00:00
#SBATCH -a 1-512
#SBATCH -n 4

module purge
module load apps/gcc/R/4.4.2

echo "Running: idx = ${SLURM_ARRAY_TASK_ID}"

Rscript p_s2_1_save_predicted_risks_large_sample.R ${SLURM_ARRAY_TASK_ID} > p_s2_1_save_predicted_risks_large_sample.${SLURM_ARRAY_TASK_ID}.out