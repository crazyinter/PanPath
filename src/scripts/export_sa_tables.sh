#!/bin/bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
# --- end portable project root ---

source /root/miniforge3/etc/profile.d/conda.sh
conda activate panpath-graph
H5=$ROOT/data/08_saureus/ppanggolin_out/pangenome.h5
OUT=$ROOT/data/08_saureus/ppanggolin_out
ppanggolin write_genomes -p "$H5" -o "$OUT" --table -c 4 -f
echo "=== table dir ==="
ls "$OUT/table" | head -5
echo "table count: $(ls "$OUT/table" | wc -l)"
