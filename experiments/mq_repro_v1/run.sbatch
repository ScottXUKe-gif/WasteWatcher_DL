#!/bin/bash
#SBATCH --job-name=wwdl_mq_repro_v1
#SBATCH --account=gerstein
#SBATCH --partition=day
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=experiments/mq_repro_v1/slurm-%j.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=k.xu@yale.edu

# ADR-013 Decision 5. Run from the repo root: sbatch experiments/mq_repro_v1/run.sbatch
# Vendored stages run in .venv-mq (Python 3.12, envs/mq-requirements.txt); the comparison runs in wwdl.
set -euo pipefail
ROOT=$PWD
MQ=$ROOT/third_party/microbe_quant
export PYTHONPATH=$MQ/src
PYMQ=$ROOT/.venv-mq/bin/python
PYWW=/gpfs/gibbs/project/gerstein/kx44/conda_envs/WasteWatcher/bin/python
echo "commit: $(git rev-parse --short HEAD)  node: $(hostname)  $($PYMQ --version)"
(cd $MQ && sha256sum -c <(awk -F'`' '/^\| `[0-9a-f]{64}`/{print $2"  "$4}' VENDOR.md) --quiet) && echo "vendored hashes ok"
rm -rf $MQ/outputs
cd $MQ
for s in 01_build_dataset 02_backtest_classical 03_backtest_count_model 05_evaluate 12_external_validation_tx; do
  echo "== $s  $(date +%T)"
  $PYMQ scripts/$s.py
done
cd $ROOT
$PYWW scripts/check_mq_repro.py
echo "done $(date +%T)"
