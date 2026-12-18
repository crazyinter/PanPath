#!/usr/bin/env bash
set -euo pipefail
MM=/root/miniforge3/envs/panpath-graph/bin/minimap2
FA=/mnt/g/DoubaoData/chats/2026-12-17/PanPath/data/03_processed/anchor_308/rep_cds_308.fasta
OUT=/root/panpath_anchor/rep_cds_sr.mmi
echo "building index..."
time "$MM" -k 5 -w 3 -d "$OUT" "$FA"
ls -la "$OUT"
