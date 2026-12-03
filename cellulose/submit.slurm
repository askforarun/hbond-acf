#!/usr/bin/env bash
#SBATCH --job-name=cellulose_DP8_600K
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=24:00:00
#SBATCH --output=slurm-%j.out
#SBATCH --error=slurm-%j.err
set -euo pipefail
cd -- "${SLURM_SUBMIT_DIR:?}"
exec ./run.sh
