#!/usr/bin/env bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
# --- end portable project root ---

set -euo pipefail

BASE="https://datacat.liverpool.ac.uk/3008"
OUT="$ROOT/data/06_external/liverpool"
cd "$OUT"

echo "start genomes download at $(date)"
curl -fL --retry 5 --retry-delay 10 -o genomes.zip "$BASE/7/genomes.zip"
echo "download finished at $(date), size: $(du -h genomes.zip | cut -f1)"
echo "=== verify zip ==="
unzip -t genomes.zip > /dev/null && echo "ZIP_OK" || echo "ZIP_CORRUPT"
