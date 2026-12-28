#!/bin/bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
WORK="${PANPATH_WORK:-$ROOT/.work}"
# --- end portable project root ---

source /root/miniforge3/etc/profile.d/conda.sh
conda activate panpath-graph
FASTA=$ROOT/data/08_saureus/fasta
MMI=$WORK/sa_anchor/node_rep.mmi
GD=/tmp/sa_dbg
mkdir -p "$GD"
gid=1280.10029
wgsim -e 0.01 -d 350 -1 150 -2 150 -N 300000 \
  "$FASTA/$gid.fasta" "$GD/R1.fastq" /dev/null 2>"$GD/wgsim.err"
echo "R1 lines: $(wc -l < "$GD/R1.fastq")"
echo "wgsim.err lines: $(wc -l < "$GD/wgsim.err")"
minimap2 -t 2 -N 30 --secondary=yes "$MMI" "$GD/R1.fastq" \
  > "$GD/out.paf" 2>"$GD/mm.err"
echo "PAF lines: $(wc -l < "$GD/out.paf")"
head -1 "$GD/out.paf"
python - "$GD/out.paf" "$GD/test.npz" 7933 <<'PY'
import sys, numpy as np
paf, out, nnode = sys.argv[1], sys.argv[2], int(sys.argv[3])
best = {}
for line in open(paf):
    p = line.rstrip("\n").split("\t")
    q = p[0]; m = int(p[9])
    if q not in best or m > best[q][1]:
        best[q] = (p[5], m)
reads = np.zeros(nnode, dtype=np.int32)
for q, (t, m) in best.items():
    reads[int(t.replace("node_", ""))] += 1
np.savez(out, g_reads=reads)
print("best:", len(best), "nonzero nodes:", (reads > 0).sum())
PY
