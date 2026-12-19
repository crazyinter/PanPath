#!/usr/bin/env bash
set -euo pipefail

BASE="https://datacat.liverpool.ac.uk/3008"
OUT="/mnt/g/DoubaoData/chats/2026-12-17/PanPath/data/06_external/liverpool"

mkdir -p "$OUT"
cd "$OUT"

fetch() {
  local sub="$1"
  local name="$2"
  echo ">>> downloading $name (doc $sub)"
  curl -fL --retry 3 --retry-delay 5 -o "$name" "$BASE/$sub"
  echo "    saved $name ($(du -h "$name" | cut -f1))"
}

# correct document IDs from raw HTML
fetch "8/README.md" "README.md"
fetch "2/meta_data_tidy.txt" "meta_data_tidy.txt"
fetch "4/meta_data_bv_brc_format.txt" "meta_data_bv_brc_format.txt"
fetch "9/accession_mapping.csv" "accession_mapping.csv"
fetch "3/annots.zip" "annots.zip"

echo "=== SMALL FILES DONE ==="
ls -la
