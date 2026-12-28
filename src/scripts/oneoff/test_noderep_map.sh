#!/usr/bin/env bash
set -euo pipefail
MM=/root/miniforge3/envs/panpath-graph/bin/minimap2
ROOT=$WORK/panpath_anchor
WORK="${PANPATH_WORK:-$ROOT/.work}"
FA=$ROOT/node_rep_cds.fasta
MMI=$ROOT/node_rep.mmi
GID=562.100023
R1=$ROOT/pilot/$GID/R1.fastq
OUT=$ROOT/pilot/$GID/node_hits.paf

echo "=== build index ==="
time "$MM" -k 15 -w 10 -d "$MMI" "$FA"
ls -la "$MMI"

echo "=== map reads ==="
time "$MM" -t 16 -N 30 --secondary=yes "$MMI" "$R1" > "$OUT"
echo "paf lines: $(wc -l < "$OUT")"
echo "=== mapq distribution ==="
awk '{print $12}' "$OUT" | sort -n | uniq -c | head
echo "=== distinct nodes hit (col6) ==="
awk '{print $6}' "$OUT" | sort -u | wc -l
head -2 "$OUT"
