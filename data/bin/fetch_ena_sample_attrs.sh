#!/bin/bash
# Sample-level ENA metadata (no reads) for studies whose site structure must be checked (ADR-009 probe B).
# Usage (from repo root): bash data/bin/fetch_ena_sample_attrs.sh PRJEB102331 [more accessions]
set -euo pipefail
OUT=data/external/ena_survey/samples
mkdir -p "$OUT"
API=https://www.ebi.ac.uk/ena/portal/api/search
for acc in "$@"; do
  curl -sS -A "generic-metadata-client/1.0" --max-time 600 -o "$OUT/${acc}.tsv" \
    --data-urlencode "result=sample" --data-urlencode "query=study_accession=\"$acc\"" \
    --data-urlencode "fields=sample_accession,sample_alias,sample_title,description,location,isolation_source,collection_date,lat,lon" \
    --data-urlencode "format=tsv" --data-urlencode "limit=0" "$API"
  echo "$acc: $(($(wc -l < "$OUT/${acc}.tsv") - 1)) samples"
done
