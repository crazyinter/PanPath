#!/usr/bin/env bash
# --- portable work root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
WORK="${PANPATH_WORK:-$ROOT/.work}"
# --- end portable work root ---

set -euo pipefail
MM=/root/miniforge3/envs/panpath-graph/bin/minimap2
FA=$WORK/panpath_anchor/linear/mg1655_cds.fasta
OUT=$WORK/panpath_anchor/mg1655.mmi
"$MM" -k 15 -w 10 -d "$OUT" "$FA"
ls -la "$OUT"
