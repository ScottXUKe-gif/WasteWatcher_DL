#!/bin/bash
#SBATCH --job-name=wwdl_tx_bridge
#SBATCH --account=gerstein
#SBATCH --partition=day
#SBATCH --cpus-per-task=16
#SBATCH --mem=110G
#SBATCH --time=01:00:00
#SBATCH --output=experiments/wwscan_val_v1/tx_bridge/slurm-%j.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=k.xu@yale.edu

# ADR-017a: 10-run Texas pipeline-bridging check through the exact WWSCAN Kraken2/Bracken worker.
set -euo pipefail
PY=/gpfs/gibbs/project/gerstein/kx44/conda_envs/WasteWatcher/bin/python
echo "commit: $(git rev-parse --short HEAD)  node: $(hostname)"
bash data/bin/process_wwscan_batch.sh \
    data/external/wastewaterscan/tx_bridge_10.tsv 0 10 \
    data/processed/tx_bridge \
    experiments/wwscan_val_v1/tx_bridge/timing.tsv
$PY scripts/eval_tx_bridge.py
