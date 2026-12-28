#!/usr/bin/env bash
set -euo pipefail
API="https://www.ebi.ac.uk/ena/portal/api/search"

curl -fG "$API" \
  --data-urlencode "result=read_run" \
  --data-urlencode 'query=study_accession="PRJEB73819"' \
  --data-urlencode "fields=run_accession,sample_accession,sample_alias,sample_title,sample_description,experiment_title" \
  --data-urlencode "format=json"
