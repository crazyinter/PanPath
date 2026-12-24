#!/usr/bin/env bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
# --- end portable project root ---

DIR="$ROOT/data/06_external/liverpool"
F="$DIR/genomes.zip"
TOTAL=1198522368

if [[ -f "$F.aria2" ]]; then
  echo "STATUS: DOWNLOADING"
else
  echo "STATUS: DONE"
fi

b=$(stat -c '%b' "$F")
alloc=$((b * 512))
pct=$(awk -v a="$alloc" -v t="$TOTAL" 'BEGIN { printf "%.1f", a/t*100 }')
echo "allocated bytes : $alloc"
echo "target bytes    : $TOTAL"
echo "progress        : ${pct}%"
