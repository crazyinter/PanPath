#!/bin/bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
# --- end portable project root ---

cd $ROOT
source /root/miniforge3/etc/profile.d/conda.sh
conda activate panpath-graph
mkdir -p data/06_external/liverpool/real_evidence
python src/scripts/anchor_real_reads.py
