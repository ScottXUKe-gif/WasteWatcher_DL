#!/bin/bash
#SBATCH --job-name=wwdl_qc_inject
#SBATCH --account=gerstein
#SBATCH --partition=day
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=04:00:00
#SBATCH --array=0-25
#SBATCH --output=experiments/qc_injection_v1/slurm-%A_%a.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=k.xu@yale.edu

# ADR-019: one (cohort, perturbation, strength) cell x 20 seeds per array task. Summarise afterwards with
#   python scripts/summarize_qc_injection.py experiments/qc_injection_v1/config.yaml
set -euo pipefail
PY=/gpfs/gibbs/project/gerstein/kx44/conda_envs/WasteWatcher/bin/python
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
echo "commit: $(git rev-parse --short HEAD)  node: $(hostname)  task: ${SLURM_ARRAY_TASK_ID}"
$PY scripts/run_qc_injection.py experiments/qc_injection_v1/config.yaml "${SLURM_ARRAY_TASK_ID}"
