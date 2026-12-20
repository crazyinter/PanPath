#!/bin/bash
# 限制 BLAS/OpenMP 线程，避免与其他任务争抢全部核
export OMP_NUM_THREADS=4
export MKL_NUM_THREADS=4
export OPENBLAS_NUM_THREADS=4
export NUMEXPR_NUM_THREADS=4
cd /mnt/g/DoubaoData/chats/2026-12-17/PanPath
source /root/miniforge3/etc/profile.d/conda.sh
conda activate panpath-ml
mkdir -p data/05_results/wp17_controls
python src/scripts/shuffled_label_control.py
