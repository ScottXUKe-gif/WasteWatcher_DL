#!/bin/bash
# ADR-017 worker: download paired FASTQs from ENA HTTPS to scratch, run Kraken2 + Bracken (-l G -t 10), delete FASTQs.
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

module load Kraken2/2.1.3-gompi-2020b

if [ ! -f "$TIMING" ]; then
    printf "run_accession\tstatus\tdl_sec\tk2_sec\tbracken_sec\ttotal_sec\n" > "$TIMING"
fi

# Extract slice of (run_accession, fastq_ftp) using Python for safe TSV column lookup
mapfile -t LINES < <($PY -c "
import pandas as pd, sys
df = pd.read_csv(sys.argv[1], sep='\t', dtype=str)
sub = df.iloc[int(sys.argv[2]):int(sys.argv[2])+int(sys.argv[3])]
for r in sub.itertuples():
    print(f'{r.run_accession}\t{r.fastq_ftp}')
" "$TSV" "$START" "$COUNT")

for LINE in "${LINES[@]}"; do
    RUN="${LINE%%$'\t'*}"
    FTPS="${LINE#*$'\t'}"
    R1_URL="https://${FTPS%%;*}"
    R2_URL="https://${FTPS#*;}"
    KREP="$OUT/kreport/${RUN}.kreport"
    BRK="$OUT/bracken/${RUN}.bracken"

    if [ -s "$BRK" ] && [ -s "$KREP" ]; then
        echo "[skip] $RUN already complete"
        continue
    fi

    T0=$(date +%s)
    F1="$TMP/${RUN}_1.fastq.gz"
    F2="$TMP/${RUN}_2.fastq.gz"

    echo "[dl] $RUN"
    curl -fsSL --retry 4 --retry-delay 5 "$R1_URL" -o "$F1"
    curl -fsSL --retry 4 --retry-delay 5 "$R2_URL" -o "$F2"
    gzip -t "$F1" "$F2"
    T1=$(date +%s)

    echo "[kraken2] $RUN"
    kraken2 --db "$DB" --threads "$THREADS" --paired --gzip-compressed \
        --report "$KREP" --output /dev/null "$F1" "$F2"
    rm -f "$F1" "$F2"
    T2=$(date +%s)

    echo "[bracken] $RUN"
    $BRACKEN -i "$KREP" -k "$DB/database150mers.kmer_distrib" -o "$BRK" -l G -t 10
    T3=$(date +%s)

    printf "%s\tok\t%d\t%d\t%d\t%d\n" "$RUN" "$((T1-T0))" "$((T2-T1))" "$((T3-T2))" "$((T3-T0))" >> "$TIMING"
    echo "[done] $RUN dl=$((T1-T0))s k2=$((T2-T1))s brk=$((T3-T2))s total=$((T3-T0))s"
done
