#!/bin/bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
# --- end portable project root ---

# T1.4 碱基级序列图构建（minigraph 快速结构骨架）
# 在 WSL 内运行；输入为各基因组解压后的 genomic.fna
set -e
PAN=$ROOT
BIN=/root/miniforge3/envs/panpath-graph/bin
MG=$BIN/minigraph
RAW=$PAN/data/01_raw/genomes
OUT=$PAN/graphs/sequence_graph
mkdir -p "$OUT"

# 1. 确保 fna 已解压
FNA_FILES=()
for d in "$RAW"/*/; do
  fna_gz=$(find "$d" -name '*_genomic.fna.gz' | head -1)
  fna="${fna_gz%.gz}"
  if [ ! -f "$fna" ]; then gunzip -k "$fna_gz"; fi
  FNA_FILES+=("$fna")
done
echo "输入基因组数: ${#FNA_FILES[@]}"

# 2. minigraph 构建 GFA（第一个为参考骨架，保留 >50bp 结构变异与路径）
#    -x ggs = 增量图生成预设（含碱基比对与样本 walk 路径输出）
GFA=$OUT/ecoli_pangenome.gfa
$MG -x ggs -t 8 -o "$GFA" "${FNA_FILES[@]}"

# 3. 图统计
$BIN/odgi stats -i "$GFA" -S > "$OUT/graph_stats.txt" 2>/dev/null || true
echo "序列图构建完成: $GFA"
echo "--- 节点/边统计 ---"
grep -c '^S' "$GFA" | xargs echo "节点数:"
grep -c '^L' "$GFA" | xargs echo "边数:"
grep -c '^W' "$GFA" | xargs echo "路径数:"
