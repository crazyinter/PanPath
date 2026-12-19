#!/usr/bin/env bash
set -euo pipefail

OUT="/mnt/g/DoubaoData/chats/2026-12-17/PanPath/data/06_external/liverpool"
mkdir -p "$OUT"
curl -fsSL "https://datacat.liverpool.ac.uk/3008/" -o "$OUT/record_page.html"
echo "saved html, size: $(wc -c < "$OUT/record_page.html")"
echo "=== all hrefs containing 3008 ==="
grep -oE 'href="[^"]*"' "$OUT/record_page.html" | grep -E '3008|README|genomes|meta_data|annots' | sort -u
