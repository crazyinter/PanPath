#!/bin/bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
# --- end portable project root ---

export OMP_NUM_THREADS=4
export MKL_NUM_THREADS=4
export OPENBLAS_NUM_THREADS=4
cd $ROOT
source /root/miniforge3/etc/profile.d/conda.sh
conda activate panpath-ml
python src/scripts/kp_pipeline.py
