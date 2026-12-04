#!/bin/bash
#SBATCH --job-name=wwdl_lowdepth_real
#SBATCH --account=gerstein
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=experiments/lowdepth_v1/real/slurm-%A_%a.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=k.xu@yale.edu
# Run from the repo root: sbatch experiments/lowdepth_v1/real/run.sbatch
set -euo pipefail
PY=/gpfs/gibbs/project/gerstein/kx44/conda_envs/WasteWatcher/bin/python
echo "commit: $(git rev-parse --short HEAD)  node: $(hostname)  task: real"
$PY scripts/run_lowdepth.py experiments/lowdepth_v1/config.yaml real
