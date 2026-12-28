#!/usr/bin/env bash
# --- portable work root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
WORK="${PANPATH_WORK:-$ROOT/.work}"
# --- end portable work root ---

set -euo pipefail
MM=/root/miniforge3/envs/panpath-graph/bin/minimap2
MUT=$WORK/panpath_anchor/mutation
GENES=$MUT/three_genes_dna.fasta
cat "$MUT/gyrA_dna_sequence.fasta" "$MUT/parC_dna_sequence.fasta" \
    "$MUT/parE_dna_sequence.fasta" > "$GENES"
"$MM" -k 15 -w 10 -d "$MUT/three_genes.mmi" "$GENES"
ls -la "$MUT/three_genes.mmi"
