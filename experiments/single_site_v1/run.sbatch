#!/bin/bash
#SBATCH --job-name=wwdl_single_site_v1
#SBATCH --account=gerstein
#SBATCH --partition=day
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=experiments/single_site_v1/slurm-%j.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=k.xu@yale.edu

# Native single-site benchmark + parity check against archived reference outputs.
# Run from the repo root: sbatch experiments/single_site_v1/run.sbatch
set -euo pipefail
PY=/gpfs/gibbs/project/gerstein/kx44/conda_envs/WasteWatcher/bin/python
echo "commit: $(git rev-parse --short HEAD)  node: $(hostname)  $($PY --version)"
$PY -m pytest tests/test_single_site.py -q
$PY scripts/run_single_site.py --config experiments/single_site_v1/config.yaml --only all
$PY scripts/check_single_site_parity.py --new experiments/single_site_v1/tables --out experiments/single_site_v1/tables
