#!/usr/bin/env bash
set -euo pipefail
API="https://www.ebi.ac.uk/ena/portal/api/search"

curl -fG "$API" \
  --data-urlencode "result=read_run" \
  --data-urlencode 'query=study_accession="PRJEB73819"' \
  --data-urlencode "fields=run_accession,sample_alias,scientific_name,instrument_model,read_count,base_count,fastq_ftp,fastq_bytes,library_strategy,library_source" \
  --data-urlencode "format=json"
