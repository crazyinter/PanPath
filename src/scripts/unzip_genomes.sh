#!/usr/bin/env bash
set -euo pipefail

DIR="/mnt/g/DoubaoData/chats/2026-12-17/PanPath/data/06_external/liverpool"
cd "$DIR"

echo "=== verify zip integrity ==="
unzip -t genomes.zip > /dev/null && echo "ZIP_OK" || { echo "ZIP_CORRUPT"; exit 1; }

echo "=== unzip ==="
unzip -q -o genomes.zip
echo "=== extracted contents ==="
ls -la
if [[ -d genomes ]]; then
  echo "fna count: $(ls genomes/*.fna 2>/dev/null | wc -l)"
  ls genomes/ | head -8
fi
