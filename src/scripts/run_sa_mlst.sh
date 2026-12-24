#!/bin/bash
source /root/miniforge3/etc/profile.d/conda.sh
conda activate mlst
ROOT=/mnt/g/DoubaoData/chats/2026-12-17/PanPath
FASTA=$ROOT/data/08_saureus/fasta
OUT=$ROOT/data/08_saureus/sa_mlst.tsv
cd "$FASTA"
mlst --scheme saureus *.fasta > "$OUT" 2>/dev/null
echo "mlst rows: $(wc -l < "$OUT")"
head -3 "$OUT"
