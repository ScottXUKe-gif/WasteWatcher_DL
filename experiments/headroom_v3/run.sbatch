#!/bin/bash
#SBATCH --job-name=wwdl_headroom3
#SBATCH --account=gerstein
#SBATCH --partition=day
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --array=0-1
#SBATCH --output=experiments/headroom_v3/slurm-%A_%a.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=k.xu@yale.edu
# Run from the repo root: sbatch experiments/headroom_v3/run.sbatch   (CPU only)
set -euo pipefail
PY=/gpfs/gibbs/project/gerstein/kx44/conda_envs/WasteWatcher/bin/python
CAMPS=(2022-23 2024)
CAMP=${CAMPS[$SLURM_ARRAY_TASK_ID]}
echo "commit: $(git rev-parse --short HEAD)  node: $(hostname)  campaign: $CAMP"
$PY scripts/run_headroom_v3.py experiments/headroom_v3/config.yaml "$CAMP"
