#!/usr/bin/env bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
# --- end portable project root ---

dir="$ROOT/data/06_external/rase/ecoli_fastq"
for f in "$dir"/*.fastq.gz; do
  if gzip -t "$f" 2>/dev/null; then
    echo "OK   $(basename "$f") $(stat -c '%s' "$f")"
  else
    echo "BAD  $(basename "$f")"
  fi
done
