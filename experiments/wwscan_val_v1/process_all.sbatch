#!/bin/bash
#SBATCH --job-name=wwdl_wwscan_proc
#SBATCH --account=gerstein
#SBATCH --partition=day
#SBATCH --cpus-per-task=16
#SBATCH --mem=110G
#SBATCH --time=02:00:00
#SBATCH --array=0-21
#SBATCH --output=experiments/wwscan_val_v1/slurm-proc-%A_%a.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=k.xu@yale.edu

# ADR-017: full 426-run Kraken2 + Bracken processing for WastewaterSCAN (PRJNA1438722).
# Run ONLY after the 10-sample pilot gate passes!
set -euo pipefail
mkdir -p experiments/wwscan_val_v1/logs
CHUNK=20
START=$((SLURM_ARRAY_TASK_ID * CHUNK))
echo "commit: $(git rev-parse --short HEAD)  node: $(hostname)  task=${SLURM_ARRAY_TASK_ID} start=${START}"
bash data/bin/process_wwscan_batch.sh \
    data/external/wastewaterscan/run_list.tsv "$START" "$CHUNK" \
    data/processed/wwscan \
    "experiments/wwscan_val_v1/logs/timing_${SLURM_ARRAY_TASK_ID}.tsv"
