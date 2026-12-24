#!/bin/bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
WORK="${PANPATH_WORK:-$ROOT/.work}"
# --- end portable project root ---

source /root/miniforge3/etc/profile.d/conda.sh
conda activate panpath-graph
FASTA=$ROOT/data/08_saureus/fasta
WORK=$WORK/sa_work
NNODE=7933
NPAIR=300000
gid=1280.12323
gdir="$WORK/$gid"
mkdir -p "$gdir"
echo "gdir=$gdir"
echo "ref exists: $([ -s "$FASTA/$gid.fasta" ] && echo yes || echo NO)"
echo "which wgsim: $(which wgsim)"
wgsim -e 0.01 -d 350 -1 150 -2 150 -N "$NPAIR" \
  "$FASTA/$gid.fasta" "$gdir/R1.fastq" /dev/null
echo "wgsim exit: $?"
echo "R1: $([ -e "$gdir/R1.fastq" ] && echo exists || echo missing) size=$([ -e "$gdir/R1.fastq" ] && stat -c%s "$gdir/R1.fastq" || echo NA)"
ls -la "$gdir"
