#!/usr/bin/env bash
f="/mnt/g/DoubaoData/chats/2026-12-17/PanPath/data/06_external/rase/ecoli_fastq/ERR12778392.fastq.gz"
target=383567031
s=$(stat -c '%s' "$f")
pct=$(awk -v a="$s" -v t="$target" 'BEGIN { printf "%.1f", a/t*100 }')
echo "have=$s target=$target pct=${pct}%"
