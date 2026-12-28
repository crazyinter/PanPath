#!/usr/bin/env bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
WORK="${PANPATH_WORK:-$ROOT/.work}"
# --- end portable project root ---

# 用正确的线程参数 --num_threads 对各梯度组装 contig 重跑 RGI
set -u
WORK=$WORK/assembly_compare
OUT=$ROOT/data/05_results/wp18_assembly
source /root/miniforge3/etc/profile.d/conda.sh
conda activate assembly

: > "$OUT/rgi_rerun.log"
for g in 1 0.5 0.1 0.05 0.01 0.001; do
  tag="ecoli_$g"
  contig="$WORK/$tag/megahit/final.contigs.fa"
  echo "===== $tag =====" | tee -a "$OUT/rgi_rerun.log"
  if [ ! -s "$contig" ]; then
    echo "NO ASSEMBLY" | tee -a "$OUT/rgi_rerun.log"
    continue
  fi
  /usr/bin/time -v rgi main --input_sequence "$contig" \
    --output_file "$WORK/$tag/rgi" --input_type contig --local \
    --num_threads 8 2> "$WORK/$tag/rgi.rerun.time"
  echo "rgi: $(grep Elapsed "$WORK/$tag/rgi.rerun.time" | tr -d ' ')" | tee -a "$OUT/rgi_rerun.log"
  echo "命中记录数: $(wc -l < "$WORK/$tag/rgi.txt" 2>/dev/null)" | tee -a "$OUT/rgi_rerun.log"
done
echo "RGI RERUN DONE" | tee -a "$OUT/rgi_rerun.log"
