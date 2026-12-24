#!/bin/bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
# --- end portable project root ---

# T1.3 基因级异质图构建（PPanGGOLiN）
# 在 WSL 内运行；输入为 data/01_raw/genomes 下各基因组的 gff（含序列）
set -e
export PATH=/root/miniforge3/envs/panpath-graph/bin:$PATH
PAN=$ROOT
BIN=/root/miniforge3/envs/panpath-graph/bin
PP=$BIN/ppanggolin
RAW=$PAN/data/01_raw/genomes
OUT=$PAN/graphs/gene_graph
mkdir -p "$OUT"

# 1. 解压 gff（若尚未解压），并整理 gff 列表
LIST=$OUT/gff_list.txt
> "$LIST"
for d in "$RAW"/*/; do
  gz=$(find "$d" -maxdepth 1 -name '*_genomic.gff.gz' | head -1)
  gff=$(find "$d" -maxdepth 1 -name '*_genomic.gff' | head -1)
  if [ -z "$gff" ] && [ -n "$gz" ]; then
    gff="${gz%.gz}"
    gunzip -c "$gz" > "$gff"
  fi
  if [ -n "$gff" ]; then printf '%s\t%s\n' "$(basename "$d")" "$gff" >> "$LIST"; fi
done
echo "输入基因组数: $(wc -l < "$LIST")"

# 1b. 整理对应的 fasta 列表（NCBI gff 不含序列，需单独提供 fasta）
FLIST=$OUT/fasta_list.txt
> "$FLIST"
for d in "$RAW"/*/; do
  name=$(basename "$d")
  fgz=$(find "$d" -maxdepth 1 -name '*_genomic.fna.gz' | head -1)
  fna=$(find "$d" -maxdepth 1 -name '*_genomic.fna' | head -1)
  if [ -z "$fna" ] && [ -n "$fgz" ]; then
    fna="${fgz%.gz}"; gunzip -c "$fgz" > "$fna"
  fi
  [ -n "$fna" ] && printf '%s\t%s\n' "$name" "$fna" >> "$FLIST"
done
echo "fasta 数: $(wc -l < "$FLIST")"

# 2. 一条命令工作流（聚类+分区+RGP+输出）
$PP workflow \
  --anno "$LIST" \
  --fasta "$FLIST" \
  --output "$OUT/ppanggolin_run" \
  --cpu 8 \
  --force

# 3. 预测 RGP（基因组可塑性区域 / 基因组岛）
$PP rgp -p "$OUT/ppanggolin_run/pangenome.h5" -f

# 4. 预测 spot（插入热点，将位置对应的 RGP 聚类）
$PP spot -p "$OUT/ppanggolin_run/pangenome.h5" -f

# 5. 导出 RGP、spot 及基因家族内容
$PP write_pangenome \
  -p "$OUT/ppanggolin_run/pangenome.h5" \
  -o "$OUT/ppanggolin_run" --cpu 8 -f \
  --regions --regions_families --spots

echo "基因级图构建完成，输出目录: $OUT/ppanggolin_run"
