#!/bin/bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
# --- end portable project root ---

# 下载大肠杆菌 MG1655 参考（线性参考对照）
set -euo pipefail

BASE="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2"
OUT="$ROOT/data/01_raw/reference_MG1655"
mkdir -p "$OUT"

for f in genomic.fna.gz genomic.gff.gz cds_from_genomic.fna.gz; do
  curl -s --max-time 90 -o "$OUT/GCF_000005845.2_ASM584v2_$f" \
    "$BASE/GCF_000005845.2_ASM584v2_$f"
done
ls -lh "$OUT"
