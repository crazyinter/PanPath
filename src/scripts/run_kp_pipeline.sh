#!/bin/bash
export OMP_NUM_THREADS=4
export MKL_NUM_THREADS=4
export OPENBLAS_NUM_THREADS=4
cd /mnt/g/DoubaoData/chats/2026-12-17/PanPath
source /root/miniforge3/etc/profile.d/conda.sh
conda activate panpath-ml
python src/scripts/kp_pipeline.py
