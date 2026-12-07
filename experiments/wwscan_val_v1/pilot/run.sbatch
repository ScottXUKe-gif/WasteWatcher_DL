#!/bin/bash
#SBATCH --job-name=wwdl_wwscan_pilot
#SBATCH --account=gerstein
#SBATCH --partition=day
#SBATCH --cpus-per-task=16
#SBATCH --mem=110G
#SBATCH --time=01:00:00
#SBATCH --output=experiments/wwscan_val_v1/pilot/slurm-%j.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=k.xu@yale.edu

# ADR-017 Step 1: 10-sample pilot check for WastewaterSCAN (PRJNA1438722).
set -euo pipefail
PY=/gpfs/gibbs/project/gerstein/kx44/conda_envs/WasteWatcher/bin/python
echo "commit: $(git rev-parse --short HEAD)  node: $(hostname)"
bash data/bin/process_wwscan_batch.sh \
    data/external/wastewaterscan/pilot_10.tsv 0 10 \
    data/processed/wwscan \
    experiments/wwscan_val_v1/pilot/timing.tsv
$PY scripts/check_wwscan_pilot.py
