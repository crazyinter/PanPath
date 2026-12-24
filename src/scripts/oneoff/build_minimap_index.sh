#!/usr/bin/env bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)}"
WORK="${PANPATH_WORK:-$ROOT/.work}"
# --- end portable project root ---

set -euo pipefail
MM=/root/miniforge3/envs/panpath-graph/bin/minimap2
FA=$ROOT/data/03_processed/anchor_308/rep_cds_308.fasta
OUT=$WORK/panpath_anchor/rep_cds_sr.mmi
echo "building index..."
time "$MM" -k 5 -w 3 -d "$OUT" "$FA"
ls -la "$OUT"
