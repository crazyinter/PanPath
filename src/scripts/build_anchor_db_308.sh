#!/bin/bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
# --- end portable project root ---

# 构建 308 泛基因组 CDS 核酸 MMseqs 锚定库
set -euo pipefail

MMSEQS=/root/miniforge3/envs/panpath-graph/bin/mmseqs
PROC=$ROOT/data/03_processed
ANCHOR=$PROC/anchor_308
TMP=/tmp/mmseqs_anchor_tmp
mkdir -p "$ANCHOR/mmseqs_db" "$TMP"

# 1. 解压全部 CDS
if [ ! -f "$ANCHOR/rep_cds_308.fasta" ]; then
  echo "解压 CDS ..."
  zcat "$PROC/rep_cds_308.fasta.gz" > "$ANCHOR/rep_cds_308.fasta"
fi

# 2. 建库
echo "createdb ..."
"$MMSEQS" createdb "$ANCHOR/rep_cds_308.fasta" "$ANCHOR/mmseqs_db/cds_db"

# 3. 预索引，加速后续核酸搜索
echo "createindex ..."
"$MMSEQS" createindex "$ANCHOR/mmseqs_db/cds_db" "$TMP" --search-type 3 --threads 16

echo "完成：$ANCHOR/mmseqs_db"
ls -lh "$ANCHOR/mmseqs_db"
