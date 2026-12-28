#!/usr/bin/env bash
set -u
echo "=== verify genome 562.5845 name ==="
curl -sS --max-time 60 "https://www.bv-brc.org/api/genome/562.5845" -H "Accept: application/json" | head -c 300
echo
echo "=== feature gyrA ==="
curl -sS --max-time 60 "https://www.bv-brc.org/api/feature/?eq(genome_id,562.5845)&eq(feature_type,CDS)&eq(gene,%22gyrA%22)&select(patric_id,gene,product,start,end,strand)"
echo
echo "=== feature parC ==="
curl -sS --max-time 60 "https://www.bv-brc.org/api/feature/?eq(genome_id,562.5845)&eq(feature_type,CDS)&eq(gene,%22parC%22)&select(patric_id,gene,product,start,end,strand)"
echo
