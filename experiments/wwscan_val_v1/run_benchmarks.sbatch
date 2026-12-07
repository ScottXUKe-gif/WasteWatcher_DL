#!/bin/bash
#SBATCH --job-name=wwdl_wwscan_bench
#SBATCH --account=gerstein
#SBATCH --partition=day
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=experiments/wwscan_val_v1/slurm-bench-%j.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=k.xu@yale.edu

# ADR-017 Step 2: build WastewaterSCAN count matrix and run the 4 core external benchmarks.
set -euo pipefail
PY=/gpfs/gibbs/project/gerstein/kx44/conda_envs/WasteWatcher/bin/python
echo "commit: $(git rev-parse --short HEAD)  node: $(hostname)"
$PY scripts/run_wwscan_benchmarks.py experiments/wwscan_val_v1/config.yaml
