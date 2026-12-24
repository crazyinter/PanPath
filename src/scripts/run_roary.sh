#!/bin/bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
# --- end portable project root ---

source /root/miniforge3/etc/profile.d/conda.sh
conda activate roary
OUT=$ROOT/data/05_results/wp12_baseline/roary_out
mkdir -p "$OUT"
cd "$ROOT"
/usr/bin/time -v roary -e -n -p 16 -f "$OUT" \
  data/05_results/wp12_baseline/panaroo_input/*.gff 2>&1 | tee "$OUT/run.log"
echo "=== output files ==="
ls -la "$OUT" | grep -v '^d'
