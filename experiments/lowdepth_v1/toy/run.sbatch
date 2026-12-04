#!/bin/bash
#SBATCH --job-name=wwdl_lowdepth_toy
#SBATCH --account=gerstein
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --array=0-1
#SBATCH --output=experiments/lowdepth_v1/toy/slurm-%A_%a.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=k.xu@yale.edu
# Run from the repo root: sbatch experiments/lowdepth_v1/toy/run.sbatch
set -euo pipefail
PY=/gpfs/gibbs/project/gerstein/kx44/conda_envs/WasteWatcher/bin/python
KINDS=(linear nonlinear)
KIND=${KINDS[$SLURM_ARRAY_TASK_ID]}
echo "commit: $(git rev-parse --short HEAD)  node: $(hostname)  task: $KIND 0"
$PY scripts/run_lowdepth.py experiments/lowdepth_v1/config.yaml toy "$KIND" 0
