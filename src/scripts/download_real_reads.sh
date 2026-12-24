#!/usr/bin/env bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
# --- end portable project root ---

# WP15 批量下载 Liverpool 真实 Illumina reads（aria2c 多连接，支持断点续传）。
set -u
BASE=$ROOT
MAP=$BASE/data/06_external/liverpool/real_reads/ena_run_map.csv
OUT=$BASE/data/06_external/liverpool/real_reads/fastq
mkdir -p "$OUT"
LIMIT=${1:-150}

n=0
# 跳过表头，逐行读 isolate 与 fastq_ftp（最后一列）
tail -n +2 "$MAP" | while IFS=',' read -r isolate runacc sampleacc layout readcount basecount fastqftp strategy platform; do
  n=$((n+1))
  if [ "$n" -gt "$LIMIT" ]; then break; fi
  dir="$OUT/$isolate"
  mkdir -p "$dir"
  IFS=';' read -r f1 f2 <<< "$fastqftp"
  for fp in "$f1" "$f2"; do
    url="https://$fp"
    fn=$(basename "$fp")
    if [ -s "$dir/$fn" ] && [ ! -f "$dir/$fn.aria2" ]; then
      echo "[$n/$LIMIT] $isolate/$fn already done"
      continue
    fi
    aria2c -x16 -s16 -k1M -c --file-allocation=none --summary-interval=0 \
      -d "$dir" -o "$fn" "$url" >/dev/null 2>&1
    echo "[$n/$LIMIT] downloaded $isolate/$fn"
  done
done
echo "ALL DOWNLOADS FINISHED"
