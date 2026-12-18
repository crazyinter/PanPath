#!/usr/bin/env bash
set -euo pipefail
MM=/root/miniforge3/envs/panpath-graph/bin/minimap2
FA=/root/panpath_anchor/linear/mg1655_cds.fasta
OUT=/root/panpath_anchor/mg1655.mmi
"$MM" -k 15 -w 10 -d "$OUT" "$FA"
ls -la "$OUT"
