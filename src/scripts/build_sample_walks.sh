#!/usr/bin/env bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
# --- end portable project root ---

# PanPath WP1 - 补充：为每个样本生成图上的 walk 路径（GAF）
# 原因：minigraph 0.21-r606 建图 GFA 不写 W 行，
#       通过将每个基因组比对回 GFA（asm 预设），从 GAF 路径字段重建样本游走。
# 产出：
#   sample_walks.gaf  —— 全部样本的图比对（含节点路径，第6列）
#   sample_walks.tsv  —— 每行: 样本名  序列名  mapq  路径(>n<n 形式)
set -euo pipefail

MG=/root/miniforge3/envs/panpath-graph/bin/minigraph
PROJ=$ROOT
GFA=$PROJ/graphs/sequence_graph/ecoli_pangenome.gfa
GENOME_DIR=$PROJ/data/01_raw/genomes
OUT=$PROJ/graphs/sequence_graph
GAF=$OUT/sample_walks.gaf
TSV=$OUT/sample_walks.tsv

: > "$GAF"
: > "$TSV"

for d in "$GENOME_DIR"/*/; do
  sample=$(basename "$d")
  fna=$(find "$d" -maxdepth 1 -name '*_genomic.fna' | head -1)
  [ -z "$fna" ] && { echo "跳过(无fna): $sample"; continue; }
  echo "比对样本: $sample"
  # asm 预设 + 碱基比对，--vc 输出节点(vertex)坐标路径，GAF 写入统一文件
  "$MG" -x asm -c --vc -t 4 "$GFA" "$fna" 2>/dev/null >> "$GAF"
done

# 从 GAF 提取关键列：序列名(1)、路径(6)、mapq(11)
awk -F'\t' 'BEGIN{OFS="\t"} {print $1, $6, $11}' "$GAF" > "$TSV"

echo "------------------------------------------------------------"
echo "GAF 记录数: $(wc -l < "$GAF")"
echo "TSV 已生成: $TSV"
echo "--- 前3条路径预览(截断) ---"
cut -f2 "$TSV" | head -3 | cut -c1-100
