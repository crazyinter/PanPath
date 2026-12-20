#!/bin/bash
cd /mnt/g/DoubaoData/chats/2026-12-17/PanPath
source /root/miniforge3/etc/profile.d/conda.sh
conda activate panpath-graph
python src/scripts/build_kp_anchor.py
