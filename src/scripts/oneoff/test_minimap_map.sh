#!/usr/bin/env bash
# --- portable work root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
WORK="${PANPATH_WORK:-$ROOT/.work}"
# --- end portable work root ---

set -euo pipefail
MM=/root/miniforge3/envs/panpath-graph/bin/minimap2
IDX=$WORK/panpath_anchor/rep_cds_sr.mmi
R1=$WORK/panpath_anchor/pilot/562.100023/R1.fastq
OUT=$WORK/panpath_anchor/pilot/562.100023/minimap_hits.paf
echo "mapping..."
time "$MM" -t 16 -N 20 --secondary=yes "$IDX" "$R1" > "$OUT"
echo "paf lines: $(wc -l < "$OUT")"
echo "=== mapq distribution (col12) ==="
awk '{print $12}' "$OUT" | sort -n | uniq -c | head -20
echo "=== sample paf ==="
head -3 "$OUT"
