#!/usr/bin/env bash
set -euo pipefail

API="https://www.ebi.ac.uk/ena/portal/api/search"

echo "=== search studies by title keyword 'neighbor typing' ==="
curl -fG "$API" \
  --data-urlencode "result=read_study" \
  --data-urlencode 'query=study_title LIKE "%neighbor typing%"' \
  --data-urlencode "fields=study_accession,secondary_study_accession,study_title,center_name,first_public" \
  --data-urlencode "format=json" \
  --data-urlencode "limit=20"

echo
echo "=== search studies by keyword 'uropathogens' ==="
curl -fG "$API" \
  --data-urlencode "result=read_study" \
  --data-urlencode 'query=study_title LIKE "%uropathogen%"' \
  --data-urlencode "fields=study_accession,secondary_study_accession,study_title,center_name" \
  --data-urlencode "format=json" \
  --data-urlencode "limit=20"
