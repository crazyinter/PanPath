#!/bin/bash
cd /mnt/g/DoubaoData/chats/2026-12-17/PanPath
source /root/miniforge3/etc/profile.d/conda.sh
conda activate panpath-graph
mkdir -p data/06_external/liverpool/real_evidence
python src/scripts/anchor_real_reads.py
