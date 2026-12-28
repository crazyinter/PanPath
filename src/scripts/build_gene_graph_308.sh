#!/bin/bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
WORK="${PANPATH_WORK:-$ROOT/.work}"
# --- end portable project root ---

# T1.5 308 株大规模基因级泛基因组图（PPanGGOLiN）
# 在 WSL 内运行。为规避 drvfs 性能与兼容问题，解压与聚类在 WSL 本地进行，
# 完成后把结果复制回 G 盘 graphs/gene_graph_308，保留 25 株的 gene_graph。
set -e
export PATH=/root/miniforge3/envs/panpath-graph/bin:$PATH
PP=/root/miniforge3/envs/panpath-graph/bin/ppanggolin

PAN=$ROOT
RAW=$PAN/data/01_raw/genomes
LOCAL=$WORK/panpath308
G_OUT=$PAN/graphs/gene_graph_308

mkdir -p "$LOCAL/input" "$G_OUT"

# 1. 解压全部 gff/fna 到本地（按 accession 分子目录），并写两个列表
GFF_LIST=$LOCAL/gff_list.txt
FA_LIST=$LOCAL/fasta_list.txt
: > "$GFF_LIST"
: > "$FA_LIST"
n=0
for d in "$RAW"/*/; do
  acc=$(basename "$d")
  mkdir -p "$LOCAL/input/$acc"
  gz_gff=$(find "$d" -maxdepth 1 -name '*_genomic.gff.gz' | head -1)
  gz_fna=$(find "$d" -maxdepth 1 -name '*_genomic.fna.gz' | head -1)
  gff="$LOCAL/input/$acc/${acc}_genomic.gff"
  fna="$LOCAL/input/$acc/${acc}_genomic.fna"
  gunzip -c "$gz_gff" > "$gff"
  gunzip -c "$gz_fna" > "$fna"
  printf '%s\t%s\n' "$acc" "$gff" >> "$GFF_LIST"
  printf '%s\t%s\n' "$acc" "$fna" >> "$FA_LIST"
  n=$((n+1))
done
echo "输入基因组数: $n"

# 2. PPanGGOLiN 工作流（聚类 + 分区 + RGP + 输出），本地 IO
RUN=$LOCAL/ppanggolin_run
$PP workflow \
  --anno "$GFF_LIST" \
  --fasta "$FA_LIST" \
  --output "$RUN" \
  --cpu 16 \
  --force

# 3. RGP 与 spot
$PP rgp -p "$RUN/pangenome.h5" -f
$PP spot -p "$RUN/pangenome.h5" -f

# 4. 导出 RGP/spot/家族内容
$PP write_pangenome \
  -p "$RUN/pangenome.h5" \
  -o "$RUN" --cpu 16 -f \
  --regions --regions_families --spots

# 5. 复制结果回 G 盘
cp -r "$RUN" "$G_OUT/ppanggolin_run"
cp "$GFF_LIST" "$G_OUT/gff_list.txt"
cp "$FA_LIST" "$G_OUT/fasta_list.txt"
echo "308 株基因图构建完成，结果已回传: $G_OUT"
