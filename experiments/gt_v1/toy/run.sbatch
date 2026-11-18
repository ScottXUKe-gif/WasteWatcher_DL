#!/bin/bash
#SBATCH --job-name=wwdl_gt_toy
#SBATCH --account=gerstein
#SBATCH --partition=gpu
#SBATCH --gpus=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --array=0-11
#SBATCH --output=experiments/gt_v1/toy/slurm-%A_%a.out
#SBATCH --mail-type=BEGIN,END,FAIL,ARRAY_TASKS
#SBATCH --mail-user=k.xu@yale.edu
#SBATCH --exclude=r109u04n01
# Run from the repo root: sbatch experiments/gt_v1/toy/run.sbatch
set -euo pipefail
PY=/gpfs/gibbs/project/gerstein/kx44/conda_envs/WasteWatcher/bin/python
SETTINGS=(null temporal cross both)
SETTING=${SETTINGS[$((SLURM_ARRAY_TASK_ID / 3))]}
SEED=$((SLURM_ARRAY_TASK_ID % 3))
echo "commit: $(git rev-parse --short HEAD)  node: $(hostname)  task: $SETTING $SEED"
$PY -c "import torch, sys; ok = torch.cuda.is_available(); print('cuda ok:', ok); sys.exit(0 if ok else 3)"
$PY scripts/run_gt_toy.py experiments/gt_v1/toy/config.yaml "$SETTING" "$SEED"
