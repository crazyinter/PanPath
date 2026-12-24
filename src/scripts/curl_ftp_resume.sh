#!/usr/bin/env bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
# --- end portable project root ---

set -euo pipefail

OUT="$ROOT/data/06_external/rase/ecoli_fastq"
mkdir -p "$OUT"

# path|expected_bytes
JOBS=(
  "ERR127/090/ERR12778390/ERR12778390.fastq.gz|9928538"
  "ERR127/091/ERR12778391/ERR12778391.fastq.gz|1866321"
  "ERR127/092/ERR12778392/ERR12778392.fastq.gz|383567031"
)

for job in "${JOBS[@]}"; do
  path="${job%%|*}"
  expected="${job##*|}"
  acc=$(basename "$path" .fastq.gz)
  target="$OUT/$acc.fastq.gz"
  url="ftp://ftp.sra.ebi.ac.uk/vol1/fastq/$path"

  echo ">>> $acc expected=$expected"
  for attempt in $(seq 1 30); do
    cur=0
    [[ -f "$target" ]] && cur=$(stat -c '%s' "$target")
    if [[ "$cur" -eq "$expected" ]]; then
      echo "    complete at attempt $attempt"
      break
    fi
    echo "    attempt $attempt have=$cur"
    curl -sS -C - --max-time 600 -o "$target" "$url" || true
    sleep 2
  done

  final=$(stat -c '%s' "$target")
  if [[ "$final" -eq "$expected" ]] && gzip -t "$target" 2>/dev/null; then
    echo "    OK ($(du -h "$target" | cut -f1))"
  else
    echo "    INCOMPLETE size=$final"
  fi
done

echo "=== ALL DONE ==="
ls -la "$OUT"
