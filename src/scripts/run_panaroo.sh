#!/bin/bash
source /root/miniforge3/etc/profile.d/conda.sh
conda activate panaroo
ROOT=/mnt/g/DoubaoData/chats/2026-12-17/PanPath
OUT=$ROOT/data/05_results/wp12_baseline/panaroo_out
mkdir -p "$OUT"
cd "$ROOT"
/usr/bin/time -v panaroo -i data/05_results/wp12_baseline/panaroo_input/*.gff \
  -o "$OUT" --clean-mode sensitive --remove-invalid-genes -t 16 2>&1 | tee "$OUT/run.log"
echo "=== output files ==="
ls -la "$OUT"
