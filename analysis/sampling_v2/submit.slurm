#!/bin/bash
#SBATCH --job-name=hbond_v2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=analysis/sampling_v2/slurm-%j.out
#SBATCH --error=analysis/sampling_v2/slurm-%j.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
PYTHON=/users/ass2009/miniconda3/envs/HbondMDA211/bin/python
for dataset in water cellulose; do
    "$PYTHON" analysis/sampling_v2/analyze.py "$dataset"
    for storage in reader memory; do
        "$PYTHON" analysis/sampling_v2/memory.py "$dataset" "$storage" --output-dir results/sampling_v2/memory
    done
done
