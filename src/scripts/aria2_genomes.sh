#!/usr/bin/env bash
set -euo pipefail

URL="https://datacat.liverpool.ac.uk/3008/7/genomes.zip"
OUT="/mnt/g/DoubaoData/chats/2026-12-17/PanPath/data/06_external/liverpool"
cd "$OUT"

echo "aria2 start at $(date)"
aria2c \
  --max-connection-per-server=16 \
  --split=16 \
  --min-split-size=1M \
  --max-tries=10 \
  --retry-wait=5 \
  --file-allocation=none \
  --continue=true \
  --summary-interval=15 \
  --console-log-level=warn \
  -d "$OUT" \
  -o genomes.zip \
  "$URL"
echo "aria2 finished at $(date), size: $(du -h genomes.zip | cut -f1)"
unzip -t genomes.zip > /dev/null && echo "ZIP_OK" || echo "ZIP_CORRUPT"
