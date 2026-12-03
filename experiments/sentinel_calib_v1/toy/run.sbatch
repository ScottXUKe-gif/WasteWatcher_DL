#!/bin/bash
#SBATCH --job-name=wwdl_calib_toy
#SBATCH --account=gerstein
#SBATCH --partition=day
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --array=0-8
#SBATCH --output=experiments/sentinel_calib_v1/toy/slurm-%A_%a.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=k.xu@yale.edu
# Run from the repo root: sbatch experiments/sentinel_calib_v1/toy/run.sbatch   (CPU only)
set -euo pipefail
PY=/gpfs/gibbs/project/gerstein/kx44/conda_envs/WasteWatcher/bin/python
RUNS=(ramp noramp psent)
RUN=${RUNS[$((SLURM_ARRAY_TASK_ID / 3))]}
SEED=$((SLURM_ARRAY_TASK_ID % 3))
echo "commit: $(git rev-parse --short HEAD)  node: $(hostname)  task: $RUN $SEED"
$PY scripts/run_sentinel_calib.py experiments/sentinel_calib_v1/config.yaml toy "$RUN" "$SEED"
