#!/usr/bin/env bash
# --- portable work root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
WORK="${PANPATH_WORK:-$ROOT/.work}"
# --- end portable work root ---

set -u
ls -la $WORK/panpath_anchor/real_reads/
echo "--- gzip integrity ---"
for f in $WORK/panpath_anchor/real_reads/*.fastq.gz; do
  [ -e "$f" ] || continue
  if gzip -t "$f" 2>/dev/null; then
    echo "$f OK"
  else
    echo "$f CORRUPT -> removing"
    rm -f "$f"
  fi
done
echo "--- after ---"
ls -la $WORK/panpath_anchor/real_reads/
