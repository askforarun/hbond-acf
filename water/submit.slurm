#!/usr/bin/env bash
#SBATCH --job-name=water300_300ps
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=04:00:00
#SBATCH --output=slurm-%j.out
#SBATCH --error=slurm-%j.err
set -euo pipefail
cd -- "${SLURM_SUBMIT_DIR:?}"
export OPENMM_CPU_THREADS=4
exec /users/ass2009/miniconda3/envs/AmberTools25/bin/python -u run.py --threads 4 --duration-ps 300 --frame-interval-ps 0.004
