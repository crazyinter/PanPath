#!/usr/bin/env bash
dir="/mnt/g/DoubaoData/chats/2026-12-17/PanPath/data/06_external/rase/ecoli_fastq"
for f in "$dir"/*.fastq.gz; do
  if gzip -t "$f" 2>/dev/null; then
    echo "OK   $(basename "$f") $(stat -c '%s' "$f")"
  else
    echo "BAD  $(basename "$f")"
  fi
done
