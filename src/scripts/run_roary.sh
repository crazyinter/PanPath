#!/bin/bash
source /root/miniforge3/etc/profile.d/conda.sh
conda activate roary
ROOT=/mnt/g/DoubaoData/chats/2026-12-17/PanPath
OUT=$ROOT/data/05_results/wp12_baseline/roary_out
mkdir -p "$OUT"
cd "$ROOT"
/usr/bin/time -v roary -e -n -p 16 -f "$OUT" \
  data/05_results/wp12_baseline/panaroo_input/*.gff 2>&1 | tee "$OUT/run.log"
echo "=== output files ==="
ls -la "$OUT" | grep -v '^d'
