#!/bin/bash
#SBATCH --job-name=wwdl_online_step0
#SBATCH --account=gerstein
#SBATCH --partition=day
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --array=0-1
#SBATCH --output=experiments/sentinel_online_v1/real/slurm-%A_%a.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=k.xu@yale.edu
# ADR-011 step 0. Run from the repo root: sbatch experiments/sentinel_online_v1/real/step0.sbatch   (CPU only)
set -euo pipefail
PY=/gpfs/gibbs/project/gerstein/kx44/conda_envs/WasteWatcher/bin/python
CAMPS=(2024 2022-23)
CAMP=${CAMPS[$SLURM_ARRAY_TASK_ID]}
echo "commit: $(git rev-parse --short HEAD)  node: $(hostname)  campaign: $CAMP"
$PY scripts/diag_online_oracle.py experiments/sentinel_online_v1/config.yaml real "$CAMP"
