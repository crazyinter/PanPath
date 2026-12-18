#!/usr/bin/env bash
set -euo pipefail
SEQKIT=/root/miniforge3/envs/panpath-graph/bin/seqkit
REP=/mnt/g/DoubaoData/chats/2026-12-17/PanPath/data/03_processed/anchor_308/rep_cds_308.fasta
ROOT=/root/panpath_anchor

echo "extracting representatives with seqkit..."
time "$SEQKIT" grep -f "$ROOT/node_rep_locus.txt" "$REP" > "$ROOT/node_rep_extracted.fasta"
echo "extracted sequences: $(grep -c '^>' "$ROOT/node_rep_extracted.fasta")"

echo "renaming headers..."
python3 /mnt/g/DoubaoData/chats/2026-12-17/PanPath/src/scripts/rename_node_fasta.py

echo "final fasta:"
head -2 "$ROOT/node_rep_cds.fasta"
ls -la "$ROOT/node_rep_cds.fasta"
grep -c '^>' "$ROOT/node_rep_cds.fasta"
