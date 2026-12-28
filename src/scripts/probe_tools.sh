#!/bin/bash
echo "=== conda envs ==="
conda env list
echo "=== tools in graph env ==="
source /root/miniforge3/etc/profile.d/conda.sh
conda activate panpath-graph
for t in minigraph ppanggolin mmseqs minimap2 seqkit pggb cactus roary panaroo pirate vg wgsim; do
  p=$(command -v "$t" 2>/dev/null)
  if [ -n "$p" ]; then echo "$t: $p"; else echo "$t: MISSING"; fi
done
