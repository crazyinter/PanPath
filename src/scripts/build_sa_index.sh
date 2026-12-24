#!/bin/bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
WORK="${PANPATH_WORK:-$ROOT/.work}"
# --- end portable project root ---

source /root/miniforge3/etc/profile.d/conda.sh
conda activate panpath-graph
ANCHOR=$ROOT/data/08_saureus/anchor
mkdir -p $WORK/sa_anchor
minimap2 -d $WORK/sa_anchor/node_rep.mmi "$ANCHOR/node_rep.fasta"
ls -la $WORK/sa_anchor/node_rep.mmi
