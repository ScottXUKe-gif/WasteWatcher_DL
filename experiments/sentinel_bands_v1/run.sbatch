#!/bin/bash
#SBATCH --job-name=wwdl_display_dumps
#SBATCH --account=gerstein
#SBATCH --partition=day
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=experiments/sentinel_bands_v1/slurm-%j.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=k.xu@yale.edu

# ADR-014 display dumps (both). Run from the repo root: sbatch experiments/sentinel_bands_v1/run.sbatch
set -uo pipefail
PY=/gpfs/gibbs/project/gerstein/kx44/conda_envs/WasteWatcher/bin/python
echo "commit: $(git rev-parse --short HEAD)  node: $(hostname)"
rc=0
$PY scripts/dump_sentinel_bands.py || rc=1
for c in 2022-23 2024; do $PY scripts/dump_factor_loadings.py "$c" || rc=1; done
echo "exit $rc"; exit $rc
