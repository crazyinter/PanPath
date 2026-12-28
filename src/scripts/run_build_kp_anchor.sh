#!/bin/bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
# --- end portable project root ---

cd $ROOT
source /root/miniforge3/etc/profile.d/conda.sh
conda activate panpath-graph
python src/scripts/build_kp_anchor.py
