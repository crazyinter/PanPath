#!/bin/bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
WORK="${PANPATH_WORK:-$ROOT/.work}"
# --- end portable project root ---

source /root/miniforge3/etc/profile.d/conda.sh
conda activate panpath-graph
FASTA=$ROOT/data/08_saureus/fasta
EVID=$ROOT/data/08_saureus/evidence
MMI=$WORK/sa_anchor/node_rep.mmi
WORK=$WORK/sa_work
NNODE=7933
NPAIR=300000
mkdir -p "$EVID" "$WORK"

gen_evidence() {
  local gid=$1
  local out="$EVID/$gid.npz"
  # 已有且非零才跳过
  if [ -s "$out" ]; then
    local nz=$(python -c "import numpy as np,sys; print(int((np.load(sys.argv[1])['g_reads']>0).sum()))" "$out" 2>/dev/null)
    if [ "$nz" -gt 0 ] 2>/dev/null; then return 0; fi
    rm -f "$out"
  fi
  local gdir="$WORK/$gid"
  mkdir -p "$gdir"
  wgsim -e 0.01 -d 350 -1 150 -2 150 -N "$NPAIR" \
    "$FASTA/$gid.fasta" "$gdir/R1.fastq" /dev/null >/dev/null 2>&1
  if [ ! -s "$gdir/R1.fastq" ]; then echo "WGSIM_FAIL $gid"; rm -rf "$gdir"; return 1; fi
  minimap2 -t 2 -N 30 --secondary=yes "$MMI" "$gdir/R1.fastq" \
    > "$gdir/out.paf" 2>/dev/null
  if [ ! -s "$gdir/out.paf" ]; then echo "MAP_FAIL $gid"; rm -rf "$gdir"; return 1; fi
  python - "$gdir/out.paf" "$out" "$NNODE" <<'PY'
import sys, numpy as np
paf, out, nnode = sys.argv[1], sys.argv[2], int(sys.argv[3])
best = {}
for line in open(paf):
    p = line.rstrip("\n").split("\t")
    if len(p) < 10:
        continue
    q = p[0]; m = int(p[9])
    if q not in best or m > best[q][1]:
        best[q] = (p[5], m)
reads = np.zeros(nnode, dtype=np.int32)
for q, (t, m) in best.items():
    reads[int(t.replace("node_", ""))] += 1
if reads.sum() == 0:
    sys.exit("ZERO_EVIDENCE")
np.savez(out, g_reads=reads)
PY
  if [ $? -ne 0 ]; then echo "PARSE_FAIL $gid"; rm -f "$out"; rm -rf "$gdir"; return 1; fi
  rm -rf "$gdir"
}
export -f gen_evidence
export FASTA EVID MMI WORK NNODE NPAIR

COHORT=$ROOT/data/08_saureus/sa_cohort.csv
tr -d '\r' < "$COHORT" | tail -n +2 | cut -d, -f1 | tr '\n' '\0' \
  | xargs -0 -P "${PAR:-8}" -I{} bash -c 'gen_evidence "$@"' _ {}

echo "evidence count: $(ls "$EVID"/*.npz 2>/dev/null | wc -l)"
