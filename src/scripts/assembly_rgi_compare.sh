#!/usr/bin/env bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
WORK="${PANPATH_WORK:-$ROOT/.work}"
# --- end portable project root ---

# WP18 组装-注释-RGI 路线 vs PanPath 直接锚定，按 mock 丰度梯度，记录时间/内存。
set -u
BASE=$ROOT
READS_DIR=$WORK/mock_work
WORK=$WORK/assembly_compare
OUT=$BASE/data/05_results/wp18_assembly
mkdir -p "$WORK" "$OUT"
MM=/root/miniforge3/envs/panpath-graph/bin/minimap2
G_MMI=$WORK/panpath_anchor/node_rep.mmi
GRADIENTS="1 0.5 0.1 0.05 0.01 0.001"

source /root/miniforge3/etc/profile.d/conda.sh
conda activate assembly

LOG=$OUT/run.log
: > "$LOG"

for g in $GRADIENTS; do
  tag="ecoli_$g"
  reads="$READS_DIR/$tag.fastq"
  w="$WORK/$tag"; mkdir -p "$w"
  echo "===== $tag =====" | tee -a "$LOG"

  # PanPath 直接锚定（计时+内存）
  /usr/bin/time -v "$MM" -t 8 -N 30 --secondary=yes "$G_MMI" "$reads" \
    > "$w/panpath.paf" 2> "$w/panpath.time"
  echo "panpath anchor: $(grep Elapsed $w/panpath.time | tr -d ' ')" | tee -a "$LOG"

  # megahit 组装
  /usr/bin/time -v megahit -r "$reads" -o "$w/megahit" -t 8 --min-count 11 \
    > "$w/megahit.stdout" 2> "$w/megahit.time"
  echo "megahit: $(grep Elapsed $w/megahit.time | tr -d ' ')" | tee -a "$LOG"
  contig="$w/megahit/final.contigs.fa"
  if [ ! -s "$contig" ]; then
    echo "NO ASSEMBLY for $tag" | tee -a "$LOG"
    continue
  fi

  # prokka 注释
  /usr/bin/time -v prokka --outdir "$w/prokka" --prefix s --quiet --cpus 8 \
    --kingdom Bacteria "$contig" 2> "$w/prokka.time"
  echo "prokka: $(grep Elapsed $w/prokka.time | tr -d ' ')" | tee -a "$LOG"

  # RGI 对 contig
  /usr/bin/time -v rgi main --input_sequence "$contig" --output_file "$w/rgi" \
    --input_type contig --local --threads 8 2> "$w/rgi.time"
  echo "rgi: $(grep Elapsed $w/rgi.time | tr -d ' ')" | tee -a "$LOG"
done
echo "ALL ASSEMBLY COMPARISON DONE" | tee -a "$LOG"
