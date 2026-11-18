#!/bin/bash
# Run-level metadata (no reads) for the public-data survey in docs/04_data_survey_pretraining.md,
# plus the CASPER project. ENA portal API; only public taxonomy IDs / accessions are sent.
# Usage (from repo root): bash data/bin/query_ena_survey.sh
set -euo pipefail
OUT=data/external/ena_survey
mkdir -p "$OUT"
API=https://www.ebi.ac.uk/ena/portal/api/search
UA="generic-metadata-client/1.0"
F="run_accession,study_accession,sample_accession,sample_title,collection_date,country,lat,lon,library_strategy,library_selection,library_source,instrument_platform,read_count,base_count,first_public,study_title"

# tax 527639 = wastewater metagenome, 942017 = activated sludge metagenome
for spec in "527639:WGS" "527639:Targeted-Capture" "942017:WGS"; do
  tax=${spec%%:*}; st=${spec##*:}
  curl -sS -A "$UA" --max-time 1800 -o "$OUT/ena_${tax}_${st}.tsv" \
    --data-urlencode "result=read_run" --data-urlencode "query=tax_eq($tax) AND library_strategy=\"$st\"" \
    --data-urlencode "fields=$F" --data-urlencode "format=tsv" --data-urlencode "limit=0" "$API"
done

# CASPER (SecureBio / U. Missouri), untargeted RNA-Seq
curl -sS -A "$UA" --max-time 1800 -o "$OUT/casper_PRJNA1247874.tsv" \
  --data-urlencode "result=read_run" \
  --data-urlencode "query=study_accession=\"PRJNA1247874\" OR secondary_study_accession=\"PRJNA1247874\"" \
  --data-urlencode "fields=run_accession,sample_accession,sample_title,library_strategy,library_source,library_layout,collection_date,country,read_count,base_count" \
  --data-urlencode "format=tsv" --data-urlencode "limit=0" "$API"
wc -l "$OUT"/*.tsv
