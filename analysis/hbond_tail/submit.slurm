#!/usr/bin/env bash
#SBATCH --job-name=hbond_tail
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=analysis/hbond_tail/slurm-%j.out
#SBATCH --error=analysis/hbond_tail/slurm-%j.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
exec /users/ass2009/miniconda3/envs/HbondMDA211/bin/python -u analysis/hbond_tail/analyze_tail.py "$1"
