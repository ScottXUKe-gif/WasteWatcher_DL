#!/bin/bash
#SBATCH --job-name=wwdl_imp1a_toy
#SBATCH --account=gerstein
#SBATCH --partition=gpu
#SBATCH --gpus=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --array=0-5
#SBATCH --output=experiments/impute_v1a/toy/slurm-%A_%a.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=k.xu@yale.edu
#SBATCH --exclude=r109u04n01
# Run from the repo root: sbatch experiments/impute_v1a/toy/run.sbatch
set -euo pipefail
PY=/gpfs/gibbs/project/gerstein/kx44/conda_envs/WasteWatcher/bin/python
SETTINGS=(null both)
SETTING=${SETTINGS[$((SLURM_ARRAY_TASK_ID / 3))]}
SEED=$((SLURM_ARRAY_TASK_ID % 3))
echo "commit: $(git rev-parse --short HEAD)  node: $(hostname)  task: $SETTING $SEED"
$PY -c "import torch, sys; ok = torch.cuda.is_available(); print('cuda ok:', ok); sys.exit(0 if ok else 3)"
$PY scripts/run_impute.py experiments/impute_v1a/config.yaml toy "$SETTING" "$SEED"
