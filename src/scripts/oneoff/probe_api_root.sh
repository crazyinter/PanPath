#!/usr/bin/env bash
set -u
echo "=== API root ==="
curl -sS --max-time 60 "https://www.bv-brc.org/api/" | head -c 1500
echo
echo "=== search MG1655 genome ==="
curl -sS --max-time 60 -G "https://www.bv-brc.org/api/genome/" --data-urlencode 'eq(genome_name,"Escherichia coli str. K-12 substr. MG1655")' | head -c 600
echo
