#!/usr/bin/env bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
WORK="${PANPATH_WORK:-$ROOT/.work}"
# --- end portable project root ---

# WP10 #5: scalability benchmark of graph anchoring vs read count.
set -e
BASE=$ROOT
OUT=$BASE/data/05_results/wp10_extension
WORK=$WORK/wp10_scal
MM=/root/miniforge3/envs/panpath-graph/bin/minimap2
WGSIM=/usr/bin/wgsim
MMI=$WORK/panpath_anchor/node_rep.mmi
FASTA=$BASE/data/04_external/full_fasta/562.100000.fasta
mkdir -p "$WORK" "$OUT"

GRIDS="100000 300000 500000 1000000 2000000"
RESULT_JSON=$OUT/scalability_bench.json
echo "[" > "$RESULT_JSON"
first=1

for n in $GRIDS; do
  echo "=== reads=$n ==="
  cd "$WORK"
  t0=$(date +%s.%N)
  $WGSIM -e 0.01 -d 350 -1 150 -2 150 -N "$n" "$FASTA" R1.fastq R2.fastq
  t1=$(date +%s.%N)
  wgsim_t=$(echo "$t1 - $t0" | bc)

  /usr/bin/time -v $MM -t 4 -N 30 --secondary=yes "$MMI" R1.fastq > map.paf 2> time.txt
  wall=$(grep "Elapsed (wall clock)" time.txt | sed 's/.*): //')
  rss=$(grep "Maximum resident set size" time.txt | grep -oE '[0-9]+')
  nnodes=$(cut -f6 map.paf | sort -u | wc -l)
  nlines=$(wc -l < map.paf)

  # convert wall (m:ss or h:mm:ss) to seconds
  secs=$(echo "$wall" | awk -F: 'NF==3{print $1*3600+$2*60+$3} NF==2{print $1*60+$2}')

  echo "read=$n wgsim=${wgsim_t}s anchor=${secs}s rss_kb=$rss nodes=$nnodes"
  if [ $first -eq 0 ]; then echo "," >> "$RESULT_JSON"; fi
  first=0
  cat >> "$RESULT_JSON" <<EOF
  {"n_reads": $n, "wgsim_seconds": $wgsim_t, "anchor_seconds": $secs,
   "max_rss_kbytes": $rss, "anchored_nodes": $nnodes, "paf_records": $nlines}
EOF
  rm -f R1.fastq R2.fastq map.paf time.txt
done

echo "]" >> "$RESULT_JSON"
echo "DONE"
cat "$RESULT_JSON"
