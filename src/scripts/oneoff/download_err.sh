#!/bin/bash
# --- portable work root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
WORK="${PANPATH_WORK:-$ROOT/.work}"
# --- end portable work root ---

set -e
mkdir -p $WORK/real_stool; cd $WORK/real_stool
URL="https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR102/089/ERR10298189/ERR10298189_1.fastq.gz"
curl -L --retry 8 --retry-all-errors -C - -o ERR10298189_1.fastq.gz "$URL"
ls -la ERR10298189_1.fastq.gz
/root/miniforge3/envs/panpath-graph/bin/seqkit stats ERR10298189_1.fastq.gz
