#!/usr/bin/env bash
set -euo pipefail

BASE="https://datacat.liverpool.ac.uk/3008"
OUT="/mnt/g/DoubaoData/chats/2026-12-17/PanPath/data/06_external/liverpool"
cd "$OUT"

echo "start genomes download at $(date)"
curl -fL --retry 5 --retry-delay 10 -o genomes.zip "$BASE/7/genomes.zip"
echo "download finished at $(date), size: $(du -h genomes.zip | cut -f1)"
echo "=== verify zip ==="
unzip -t genomes.zip > /dev/null && echo "ZIP_OK" || echo "ZIP_CORRUPT"
