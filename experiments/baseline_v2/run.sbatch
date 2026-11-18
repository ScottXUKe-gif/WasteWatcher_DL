#!/bin/bash
#SBATCH --job-name=wwdl_baseline_v2
#SBATCH --account=gerstein
#SBATCH --partition=gpu
#SBATCH --gpus=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --output=experiments/baseline_v2/slurm-%j.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=k.xu@yale.edu
#SBATCH --exclude=r109u04n01

# Run from the repo root: sbatch experiments/baseline_v2/run.sbatch
set -euo pipefail
export HF_HOME="$PWD/.hf_cache"
export HF_HUB_OFFLINE=1          # models are already cached at pinned revisions
PY=/gpfs/gibbs/project/gerstein/kx44/conda_envs/WasteWatcher/bin/python
echo "commit: $(git rev-parse --short HEAD)  node: $(hostname)  gpu: $(nvidia-smi -L | head -1)"
# fail fast if the GPU is not usable (a node with a broken GPU silently falls back to CPU)
$PY -c "import torch, sys; ok = torch.cuda.is_available(); print('cuda ok:', ok); sys.exit(0 if ok else 3)"
$PY scripts/run_baseline_v2.py experiments/baseline_v2/config.yaml
echo "done"
