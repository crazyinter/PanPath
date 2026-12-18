#!/usr/bin/env bash
set -euo pipefail
MM=/root/miniforge3/envs/panpath-graph/bin/minimap2
IDX=/root/panpath_anchor/rep_cds_sr.mmi
R1=/root/panpath_anchor/pilot/562.100023/R1.fastq
OUT=/root/panpath_anchor/pilot/562.100023/minimap_hits.paf
echo "mapping..."
time "$MM" -t 16 -N 20 --secondary=yes "$IDX" "$R1" > "$OUT"
echo "paf lines: $(wc -l < "$OUT")"
echo "=== mapq distribution (col12) ==="
awk '{print $12}' "$OUT" | sort -n | uniq -c | head -20
echo "=== sample paf ==="
head -3 "$OUT"
