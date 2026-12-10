#!/bin/bash
#SBATCH --job-name=01_load_qc
#SBATCH --partition=nodes
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=logs/%x_%j.out
# Submit from the project folder:  sbatch scripts/01_load_qc.slurm
set -euo pipefail
module purge
source ~/miniconda3/etc/profile.d/conda.sh
conda activate scrna
cd "$SLURM_SUBMIT_DIR"
echo "Job $SLURM_JOB_ID on $(hostname), started $(date)"
Rscript scripts/01_load_qc.R
echo "Finished $(date)"
