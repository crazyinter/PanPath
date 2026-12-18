#!/usr/bin/env bash
set -euo pipefail
MM=/root/miniforge3/envs/panpath-graph/bin/minimap2
MUT=/root/panpath_anchor/mutation
GENES=$MUT/three_genes_dna.fasta
cat "$MUT/gyrA_dna_sequence.fasta" "$MUT/parC_dna_sequence.fasta" \
    "$MUT/parE_dna_sequence.fasta" > "$GENES"
"$MM" -k 15 -w 10 -d "$MUT/three_genes.mmi" "$GENES"
ls -la "$MUT/three_genes.mmi"
