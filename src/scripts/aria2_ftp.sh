#!/usr/bin/env bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
# --- end portable project root ---

set -euo pipefail

OUT="$ROOT/data/06_external/rase/ecoli_fastq"
mkdir -p "$OUT"

RUNS=(
  "ERR127/089/ERR12778389/ERR12778389.fastq.gz"
  "ERR127/090/ERR12778390/ERR12778390.fastq.gz"
  "ERR127/091/ERR12778391/ERR12778391.fastq.gz"
  "ERR127/092/ERR12778392/ERR12778392.fastq.gz"
)

for r in "${RUNS[@]}"; do
  acc=$(basename "$r" .fastq.gz)
  echo ">>> $acc"
  aria2c \
    --ftp-user=anonymous --ftp-passwd=guest \
    --max-tries=20 --retry-wait=5 \
    --continue=true --auto-file-renaming=false \
    --max-connection-per-server=8 --split=8 --min-split-size=1M \
    --console-log-level=warn --summary-interval=20 \
    -d "$OUT" -o "$acc.fastq.gz" \
    "ftp://ftp.sra.ebi.ac.uk/vol1/fastq/$r"
done

echo "=== DONE ==="
ls -la "$OUT"
