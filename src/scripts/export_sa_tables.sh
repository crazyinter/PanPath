#!/bin/bash
source /root/miniforge3/etc/profile.d/conda.sh
conda activate panpath-graph
ROOT=/mnt/g/DoubaoData/chats/2026-12-17/PanPath
H5=$ROOT/data/08_saureus/ppanggolin_out/pangenome.h5
OUT=$ROOT/data/08_saureus/ppanggolin_out
ppanggolin write_genomes -p "$H5" -o "$OUT" --table -c 4 -f
echo "=== table dir ==="
ls "$OUT/table" | head -5
echo "table count: $(ls "$OUT/table" | wc -l)"
