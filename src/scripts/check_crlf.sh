#!/bin/bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
# --- end portable project root ---

f=$ROOT/data/08_saureus/sa_cohort.csv
file "$f"
echo "--- first line bytes ---"
head -1 "$f" | od -c
echo "--- count CR ---"
grep -c $'\r' "$f" || echo 0
