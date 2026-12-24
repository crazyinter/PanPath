#!/usr/bin/env bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
# --- end portable project root ---

set -euo pipefail

OUT="$ROOT/data/06_external/rase/ecoli_fastq"
mkdir -p "$OUT"
cd "$OUT"

RUNS=(
  "ERR127/089/ERR12778389/ERR12778389.fastq.gz"
  "ERR127/090/ERR12778390/ERR12778390.fastq.gz"
  "ERR127/091/ERR12778391/ERR12778391.fastq.gz"
  "ERR127/092/ERR12778392/ERR12778392.fastq.gz"
)

for r in "${RUNS[@]}"; do
  acc=$(basename "$r" .fastq.gz)
  if [[ -s "$acc.fastq.gz" ]]; then
    echo "skip $acc (exists)"
    continue
  fi
  echo ">>> $acc"
  curl -fL --retry 3 -o "$acc.fastq.gz" "ftp://ftp.sra.ebi.ac.uk/vol1/fastq/$r"
  echo "    $(du -h "$acc.fastq.gz" | cut -f1)"
done

echo "=== ALL ECOLI FASTQ DONE ==="
ls -la
