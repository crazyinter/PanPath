#!/bin/bash
source /root/miniforge3/etc/profile.d/conda.sh
conda activate panpath-graph
ROOT=/mnt/g/DoubaoData/chats/2026-12-17/PanPath
ANCHOR=$ROOT/data/08_saureus/anchor
mkdir -p /root/sa_anchor
minimap2 -d /root/sa_anchor/node_rep.mmi "$ANCHOR/node_rep.fasta"
ls -la /root/sa_anchor/node_rep.mmi
