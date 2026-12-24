#!/usr/bin/env bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
# --- end portable project root ---

set -euo pipefail

DIR="$ROOT/data/06_external/liverpool"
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
