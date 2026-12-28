#!/bin/bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
# --- end portable project root ---

source /root/miniforge3/etc/profile.d/conda.sh
conda activate panpath-graph
OUT=$ROOT/data/05_results/wp12_baseline/ppanggolin_out
mkdir -p "$OUT"
cd "$ROOT"
/usr/bin/time -v ppanggolin workflow \
  --fasta data/05_results/wp12_baseline/ppanggolin_fasta_list.tsv \
  -o "$OUT" -c 16 -f 2>&1 | tee "$OUT/run.log"
echo "=== output files ==="
ls -la "$OUT"
