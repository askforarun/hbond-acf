#!/usr/bin/env bash
#SBATCH --job-name=hbond_fine_sampling
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=analysis/fine_sampling/slurm-%j.out
#SBATCH --error=analysis/fine_sampling/slurm-%j.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
exec /users/ass2009/miniconda3/envs/HbondMDA211/bin/python -u analysis/fine_sampling/analyze.py "$1"
