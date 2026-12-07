#!/bin/bash
# ADR-017 worker: download paired FASTQs via NCBI SRA-Toolkit (prefetch + fasterq-dump) to scratch,
# run Kraken2 + Bracken (-l G -t 10), delete scratch files immediately.
# Per-run failures are logged explicitly without aborting subsequent runs in the batch;
# exits non-zero at the end if any run in the slice failed.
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

mkdir -p "$OUT/kreport" "$OUT/bracken" "$TMP" "$(dirname "$TIMING")"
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

process_one() {
    local RUN="$1"
    local KREP="$OUT/kreport/${RUN}.kreport"
    local BRK="$OUT/bracken/${RUN}.bracken"
    local RDIR="$TMP/$RUN"
    mkdir -p "$RDIR"
    local T0 T1 T2 T3
    T0=$(date +%s)

    echo "[dl] $RUN (prefetch + fasterq-dump)"
    if ! prefetch --max-size 20G --output-directory "$RDIR" "$RUN" || \
       ! fasterq-dump --split-files --threads "$THREADS" --temp "$RDIR" --outdir "$RDIR" "$RDIR/$RUN"; then
        rm -rf "$RDIR"
        T1=$(date +%s)
        printf "%s\tfailed_dl\t%d\t0\t0\t%d\n" "$RUN" "$((T1-T0))" "$((T1-T0))" >> "$TIMING"
        echo "[FAIL] $RUN download failed" >&2
        return 1
    fi
    local F1="$RDIR/${RUN}_1.fastq"
    local F2="$RDIR/${RUN}_2.fastq"
    if [ ! -s "$F1" ] || [ ! -s "$F2" ]; then
        rm -rf "$RDIR"
        T1=$(date +%s)
        printf "%s\tfailed_paired_fastq\t%d\t0\t0\t%d\n" "$RUN" "$((T1-T0))" "$((T1-T0))" >> "$TIMING"
        echo "[FAIL] $RUN missing non-empty paired FASTQ" >&2
        return 1
    fi
    T1=$(date +%s)

    echo "[kraken2] $RUN"
    if ! kraken2 --db "$DB" --threads "$THREADS" --paired --report "$KREP" --output /dev/null "$F1" "$F2" || [ ! -s "$KREP" ]; then
        rm -rf "$RDIR" "$KREP"
        T2=$(date +%s)
        printf "%s\tfailed_kraken2\t%d\t%d\t0\t%d\n" "$RUN" "$((T1-T0))" "$((T2-T1))" "$((T2-T0))" >> "$TIMING"
        echo "[FAIL] $RUN kraken2 failed" >&2
        return 1
    fi
    rm -rf "$RDIR"
    T2=$(date +%s)

    echo "[bracken] $RUN"
    if ! $BRACKEN -i "$KREP" -k "$DB/database150mers.kmer_distrib" -o "$BRK" -l G -t 10 || [ ! -s "$BRK" ]; then
        rm -f "$BRK"
        T3=$(date +%s)
        printf "%s\tfailed_bracken\t%d\t%d\t%d\t%d\n" "$RUN" "$((T1-T0))" "$((T2-T1))" "$((T3-T2))" "$((T3-T0))" >> "$TIMING"
        echo "[FAIL] $RUN bracken failed" >&2
        return 1
    fi
    T3=$(date +%s)

    printf "%s\tok\t%d\t%d\t%d\t%d\n" "$RUN" "$((T1-T0))" "$((T2-T1))" "$((T3-T2))" "$((T3-T0))" >> "$TIMING"
    echo "[done] $RUN dl=$((T1-T0))s k2=$((T2-T1))s brk=$((T3-T2))s total=$((T3-T0))s"
}

FAILED=()
for RUN in "${RUNS[@]}"; do
    KREP="$OUT/kreport/${RUN}.kreport"
    BRK="$OUT/bracken/${RUN}.bracken"
    if [ -s "$BRK" ] && [ -s "$KREP" ]; then
        echo "[skip] $RUN already complete"
        continue
    fi
    if ! process_one "$RUN"; then
        FAILED+=("$RUN")
    fi
done

if [ "${#FAILED[@]}" -gt 0 ]; then
    echo "ERROR: ${#FAILED[@]} run(s) failed in slice: ${FAILED[*]}" >&2
    exit 1
fi
