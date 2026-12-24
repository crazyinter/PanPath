#!/bin/bash
source /root/miniforge3/etc/profile.d/conda.sh
conda activate panpath-graph
ROOT=/mnt/g/DoubaoData/chats/2026-12-17/PanPath
FASTA=$ROOT/data/08_saureus/fasta
WORK=/root/par_test
NPAIR=300000
mkdir -p "$WORK"

test_gid() {
  local gid=$1
  local mode=$2
  local gdir="$WORK/$mode/$gid"
  mkdir -p "$gdir"
  if [ "$mode" = "redir" ]; then
    wgsim -e 0.01 -d 350 -1 150 -2 150 -N "$NPAIR" \
      "$FASTA/$gid.fasta" "$gdir/R1.fastq" /dev/null >/dev/null 2>&1
  else
    wgsim -e 0.01 -d 350 -1 150 -2 150 -N "$NPAIR" \
      "$FASTA/$gid.fasta" "$gdir/R1.fastq" /dev/null >/dev/null
  fi
  if [ -s "$gdir/R1.fastq" ]; then
    echo "OK $mode $gid"
  else
    echo "FAIL $mode $gid"
  fi
}
export -f test_gid
export FASTA WORK NPAIR

# 取前6个gid，两种模式各3个并行
COHORT=$ROOT/data/08_saureus/sa_cohort.csv
GIDS=$(tail -n +2 "$COHORT" | cut -d, -f1 | head -6)
i=0
for g in $GIDS; do
  if [ $i -lt 3 ]; then echo -e "$g\tredir"; else echo -e "$g\tplain"; fi
  i=$((i+1))
done | xargs -P 6 -n 2 bash -c 'test_gid "$@"' _
