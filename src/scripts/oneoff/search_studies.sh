#!/bin/bash
for kw in resistome susceptibility culture; do
  echo "=== $kw ==="
  curl -s "https://www.ebi.ac.uk/ena/portal/api/search?result=study&query=study_title%3D%22*${kw}*%22&fields=study_accession,study_title&format=tsv&limit=10"
done
