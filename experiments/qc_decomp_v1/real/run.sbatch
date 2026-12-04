#!/bin/bash
#SBATCH --job-name=wwdl_qc_decomp
#SBATCH --account=gerstein
#SBATCH --partition=day
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=04:00:00
#SBATCH --array=0-1
#SBATCH --output=experiments/qc_decomp_v1/real/slurm-%A_%a.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=k.xu@yale.edu
# ADR-012 A. Run from the repo root: sbatch experiments/qc_decomp_v1/real/run.sbatch   (CPU only)
set -euo pipefail
PY=/gpfs/gibbs/project/gerstein/kx44/conda_envs/WasteWatcher/bin/python
CAMPS=(2024 2022-23)
CAMP=${CAMPS[$SLURM_ARRAY_TASK_ID]}
echo "commit: $(git rev-parse --short HEAD)  node: $(hostname)  campaign: $CAMP"
$PY scripts/run_qc_decomp.py experiments/qc_decomp_v1/config.yaml real "$CAMP"
