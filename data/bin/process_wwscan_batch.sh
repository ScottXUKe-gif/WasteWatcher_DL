#!/bin/bash
# ADR-017 worker: download paired FASTQs via NCBI SRA-Toolkit (prefetch + fasterq-dump) to scratch,
# run Kraken2 + Bracken (-l G -t 10), delete scratch files immediately.
# Usage: bash data/bin/process_wwscan_batch.sh <run_list.tsv> <start_idx_0based> <count> <out_dir> [timing_log]
set -euo pipefail

TSV="$1"
START="$2"
COUNT="$3"
OUT="$4"
TIMING="${5:-$OUT/timing.tsv}"

DB="/gpfs/gibbs/data/db/kraken2/k2_standard_20240904"
PY="/gpfs/gibbs/project/gerstein/kx44/conda_envs/WasteWatcher/bin/python"
BRACKEN="$PY /gpfs/gibbs/project/gerstein/kx44/conda_envs/WasteWatcher/bin/est_abundance.py"
THREADS="${SLURM_CPUS_PER_TASK:-16}"
TMP="/vast/palmer/scratch/gerstein/kx44/wwscan_tmp/${SLURM_JOB_ID:-local}_${SLURM_ARRAY_TASK_ID:-0}"

mkdir -p "$OUT/kreport" "$OUT/bracken" "$TMP"
trap 'rm -rf "$TMP"' EXIT

module load SRA-Toolkit/3.1.1-centos_linux64
module load Kraken2/2.1.3-gompi-2020b

if [ ! -f "$TIMING" ]; then
    printf "run_accession\tstatus\tdl_sec\tk2_sec\tbracken_sec\ttotal_sec\n" > "$TIMING"
fi

mapfile -t RUNS < <($PY -c "
import pandas as pd, sys
df = pd.read_csv(sys.argv[1], sep='\t', dtype=str)
for r in df.iloc[int(sys.argv[2]):int(sys.argv[2])+int(sys.argv[3])]['run_accession']:
    print(r)
" "$TSV" "$START" "$COUNT")

for RUN in "${RUNS[@]}"; do
    KREP="$OUT/kreport/${RUN}.kreport"
    BRK="$OUT/bracken/${RUN}.bracken"

    if [ -s "$BRK" ] && [ -s "$KREP" ]; then
        echo "[skip] $RUN already complete"
        continue
    fi

    RDIR="$TMP/$RUN"
    mkdir -p "$RDIR"
    T0=$(date +%s)

    echo "[dl] $RUN (prefetch + fasterq-dump)"
    prefetch --max-size 20G --output-directory "$RDIR" "$RUN"
    fasterq-dump --split-files --threads "$THREADS" --temp "$RDIR" --outdir "$RDIR" "$RDIR/$RUN"
    F1="$RDIR/${RUN}_1.fastq"
    F2="$RDIR/${RUN}_2.fastq"
    [ -s "$F1" ] && [ -s "$F2" ]
    T1=$(date +%s)

    echo "[kraken2] $RUN"
    kraken2 --db "$DB" --threads "$THREADS" --paired --report "$KREP" --output /dev/null "$F1" "$F2"
    rm -rf "$RDIR"
    T2=$(date +%s)

    echo "[bracken] $RUN"
    $BRACKEN -i "$KREP" -k "$DB/database150mers.kmer_distrib" -o "$BRK" -l G -t 10
    T3=$(date +%s)

    printf "%s\tok\t%d\t%d\t%d\t%d\n" "$RUN" "$((T1-T0))" "$((T2-T1))" "$((T3-T2))" "$((T3-T0))" >> "$TIMING"
    echo "[done] $RUN dl=$((T1-T0))s k2=$((T2-T1))s brk=$((T3-T2))s total=$((T3-T0))s"
done
