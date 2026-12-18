#!/usr/bin/env bash
set -euo pipefail

echo '=== lab-only denominator (encoded quotes) ==='
curl -sS -D - -o /dev/null --max-time 60 \
  'https://www.bv-brc.org/api/genome_amr/?and(eq(taxon_id,562),eq(evidence,%22Laboratory%20Method%22))&select(genome_id)&limit(1)' \
  | grep -i 'content-range'

echo '=== lab-only denominator (no quotes, encoded space) ==='
curl -sS -D - -o /dev/null --max-time 60 \
  'https://www.bv-brc.org/api/genome_amr/?and(eq(taxon_id,562),eq(evidence,Laboratory%20Method))&select(genome_id)&limit(1)' \
  | grep -i 'content-range'

echo '=== lab + resistant phenotype denominator ==='
curl -sS -D - -o /dev/null --max-time 60 \
  'https://www.bv-brc.org/api/genome_amr/?and(eq(taxon_id,562),eq(evidence,Laboratory%20Method),eq(resistant_phenotype,Resistant))&select(genome_id)&limit(1)' \
  | grep -i 'content-range'
