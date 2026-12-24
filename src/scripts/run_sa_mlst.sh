#!/bin/bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
# --- end portable project root ---

source /root/miniforge3/etc/profile.d/conda.sh
conda activate mlst
FASTA=$ROOT/data/08_saureus/fasta
OUT=$ROOT/data/08_saureus/sa_mlst.tsv
cd "$FASTA"
mlst --scheme saureus *.fasta > "$OUT" 2>/dev/null
echo "mlst rows: $(wc -l < "$OUT")"
head -3 "$OUT"
