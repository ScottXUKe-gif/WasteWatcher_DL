#!/bin/bash
#SBATCH --job-name=wwdl_sentinel_toy
#SBATCH --account=gerstein
#SBATCH --partition=day
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --array=0-5
#SBATCH --output=experiments/sentinel_v1/toy/slurm-%A_%a.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=k.xu@yale.edu
# Run from the repo root: sbatch experiments/sentinel_v1/toy/run.sbatch   (CPU only)
set -euo pipefail
PY=/gpfs/gibbs/project/gerstein/kx44/conda_envs/WasteWatcher/bin/python
SETTINGS=(null both)
SETTING=${SETTINGS[$((SLURM_ARRAY_TASK_ID / 3))]}
SEED=$((SLURM_ARRAY_TASK_ID % 3))
echo "commit: $(git rev-parse --short HEAD)  node: $(hostname)  task: $SETTING $SEED"
$PY scripts/run_sentinel.py experiments/sentinel_v1/config.yaml toy "$SETTING" "$SEED"
