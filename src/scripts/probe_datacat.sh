#!/usr/bin/env bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
# --- end portable project root ---

set -euo pipefail

OUT="$ROOT/data/06_external/liverpool"
mkdir -p "$OUT"
curl -fsSL "https://datacat.liverpool.ac.uk/3008/" -o "$OUT/record_page.html"
echo "saved html, size: $(wc -c < "$OUT/record_page.html")"
echo "=== all hrefs containing 3008 ==="
grep -oE 'href="[^"]*"' "$OUT/record_page.html" | grep -E '3008|README|genomes|meta_data|annots' | sort -u
