#!/bin/bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
# --- end portable project root ---

set -e
REF=$ROOT/data/08_saureus/fasta/1280.10029.fasta
mkdir -p /tmp/wc
echo "== case A: R2=/dev/null, no stdout redirect =="
wgsim -e 0.01 -d 350 -1 150 -2 150 -N 10000 "$REF" /tmp/wc/A_R1.fastq /dev/null 2>/tmp/wc/A.err
echo "A R1 lines: $(wc -l < /tmp/wc/A_R1.fastq)"

echo "== case B: R2=/dev/null, stdout to /dev/null =="
wgsim -e 0.01 -d 350 -1 150 -2 150 -N 10000 "$REF" /tmp/wc/B_R1.fastq /dev/null >/dev/null 2>&1 || echo "B exit=$?"
echo "B R1 exists: $([ -e /tmp/wc/B_R1.fastq ] && echo yes || echo no), lines: $([ -e /tmp/wc/B_R1.fastq ] && wc -l < /tmp/wc/B_R1.fastq || echo NA)"

echo "== case C: real R2 file, stdout to /dev/null =="
wgsim -e 0.01 -d 350 -1 150 -2 150 -N 10000 "$REF" /tmp/wc/C_R1.fastq /tmp/wc/C_R2.fastq >/dev/null 2>&1 || echo "C exit=$?"
echo "C R1 lines: $(wc -l < /tmp/wc/C_R1.fastq), R2 lines: $(wc -l < /tmp/wc/C_R2.fastq)"
