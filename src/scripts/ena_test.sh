#!/usr/bin/env bash
set -euo pipefail
API="https://www.ebi.ac.uk/ena/portal/api/search"

echo "=== test 1: known accession PRJEB73819 ==="
curl -fG "$API" \
  --data-urlencode "result=read_study" \
  --data-urlencode 'query=study_accession="PRJEB73819"' \
  --data-urlencode "fields=study_accession,study_title" \
  --data-urlencode "format=json"
echo
echo "=== test 2: free text via browser search endpoint ==="
curl -fG "https://www.ebi.ac.uk/ena/browser/api/search" \
  --data-urlencode "q=RASE neighbor typing urine" \
  --data-urlencode "format=json" 2>&1 | head -c 800 || true
