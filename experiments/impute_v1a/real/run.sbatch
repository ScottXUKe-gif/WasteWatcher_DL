#!/bin/bash
#SBATCH --job-name=wwdl_imp1a_real
#SBATCH --account=gerstein
#SBATCH --partition=gpu
#SBATCH --gpus=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=08:00:00
#SBATCH --array=0-1
#SBATCH --output=experiments/impute_v1a/real/slurm-%A_%a.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=k.xu@yale.edu
#SBATCH --exclude=r109u04n01
# Run from the repo root: sbatch experiments/impute_v1a/real/run.sbatch
set -euo pipefail
PY=/gpfs/gibbs/project/gerstein/kx44/conda_envs/WasteWatcher/bin/python
CAMPS=(2022-23 2024)
CAMP=${CAMPS[$SLURM_ARRAY_TASK_ID]}
echo "commit: $(git rev-parse --short HEAD)  node: $(hostname)  campaign: $CAMP"
$PY -c "import torch, sys; ok = torch.cuda.is_available(); print('cuda ok:', ok); sys.exit(0 if ok else 3)"
$PY scripts/run_impute.py experiments/impute_v1a/config.yaml real "$CAMP"
