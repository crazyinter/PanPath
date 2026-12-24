#!/bin/bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
# --- end portable project root ---

# 限制 BLAS/OpenMP 线程，避免与其他任务争抢全部核
export OMP_NUM_THREADS=4
export MKL_NUM_THREADS=4
export OPENBLAS_NUM_THREADS=4
export NUMEXPR_NUM_THREADS=4
cd $ROOT
source /root/miniforge3/etc/profile.d/conda.sh
conda activate panpath-ml
mkdir -p data/05_results/wp16_stats
python src/scripts/bootstrap_mechanism_stats.py
