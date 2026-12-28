#!/bin/bash
# Fully inductive S. aureus per-fold reference build.
# For each fold the reference (pangenome clustering, partitions, representative
# sequences and minimap2 index) is built from the 320 training genomes only.
# All 400 isolates are then anchored to that fold's index, so test-fold genes
# absent from the training reference produce no coordinates. Resumable.
CONDA_SH="${CONDA_SH:-/root/miniforge3/etc/profile.d/conda.sh}"
# shellcheck disable=SC1090
source "$CONDA_SH"
conda activate panpath-graph

# Repository root: PANPATH_ROOT if set, otherwise two levels above this script
# (src/scripts/run_sa_inductive_build.sh).
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DEFAULT_ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"
ROOT="${PANPATH_ROOT:-$DEFAULT_ROOT}"
# Scratch space for per-fold minimap2 indexes and wgsim working files; kept
# inside the repository by default and overridable via PANPATH_WORK.
WORKROOT="${PANPATH_WORK:-$ROOT/.work}"

SA=$ROOT/data/08_saureus
FOLDROOT=$SA/inductive_folds
SCRIPTS=$ROOT/src/scripts
SPLIT=$ROOT/data/05_results/wp24b_inductive/fold_split.json
FASTA=$SA/fasta
NPAIR=300000

mkdir -p "$FOLDROOT"

gen_evidence() {
  local gid=$1 mmi=$2 nnode=$3 evid=$4 fasta=$5 work=$6 npair=$7
  local out="$evid/$gid.npz"
  if [ -s "$out" ]; then
    local nz=$(python -c "import numpy as np,sys; print(int((np.load(sys.argv[1])['g_reads']>0).sum()))" "$out" 2>/dev/null)
    if [ "$nz" -gt 0 ] 2>/dev/null; then return 0; fi
    rm -f "$out"
  fi
  local gdir="$work/$gid"
  mkdir -p "$gdir"
  wgsim -e 0.01 -d 350 -1 150 -2 150 -N "$npair" \
    "$fasta/$gid.fasta" "$gdir/R1.fastq" /dev/null >/dev/null 2>&1
  if [ ! -s "$gdir/R1.fastq" ]; then echo "WGSIM_FAIL $gid"; rm -rf "$gdir"; return 1; fi
  minimap2 -t 2 -N 30 --secondary=yes "$mmi" "$gdir/R1.fastq" \
    > "$gdir/out.paf" 2>/dev/null
  if [ ! -s "$gdir/out.paf" ]; then echo "MAP_FAIL $gid"; rm -rf "$gdir"; return 1; fi
  python - "$gdir/out.paf" "$out" "$nnode" <<'PY'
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

for f in 0 1 2 3 4; do
  FD=$FOLDROOT/fold$f
  mkdir -p "$FD/evidence"
  echo "================ FOLD $f ================"

  # 1. training-only fasta list
  python - "$SPLIT" "$f" "$FASTA" "$FD/train_list.tsv" <<'PY'
import json, sys
split, f, fasta, out = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
d = json.load(open(split))
test = set(d["folds"][str(f)])
train = [g for g in d["fold_of"] if g not in test]
with open(out, "w") as fh:
    for g in train:
        fh.write(f"{g}\t{fasta}/{g}.fasta\n")
print(f"fold {f}: training genomes = {len(train)}")
PY

  # 2. pangenome from training genomes only
  if [ ! -f "$FD/ppanggolin_out/run.log" ]; then
    mkdir -p "$FD/ppanggolin_out"
    /usr/bin/time -v ppanggolin workflow \
      --fasta "$FD/train_list.tsv" -o "$FD/ppanggolin_out" -c 12 -f \
      2>&1 | tee "$FD/ppanggolin_out/run.log"
  fi

  # 3. representative sequences, node numbering and partition labels
  python "$SCRIPTS/build_sa_anchor_perfold.py" \
    "$FD/ppanggolin_out" "$FASTA" "$FD/anchor"
  NNODE=$(python -c "import json;print(len(json.load(open('$FD/anchor/family_to_node.json'))))")
  echo "fold $f nodes: $NNODE"

  # 4. minimap2 index
  MMI=$WORKROOT/sa_ind_fold$f
  mkdir -p "$MMI"
  if [ ! -f "$MMI/node_rep.mmi" ]; then
    minimap2 -d "$MMI/node_rep.mmi" "$FD/anchor/node_rep.fasta"
  fi

  # 5. anchor all 400 isolates to this fold's coordinates
  WORK=$WORKROOT/sa_ind_work$f
  mkdir -p "$WORK"
  export -f gen_evidence
  tr -d '\r' < "$SA/sa_cohort.csv" | tail -n +2 | cut -d, -f1 | tr '\n' '\0' \
    | xargs -0 -P "${PAR:-8}" -I{} bash -c \
      'gen_evidence "$@"' _ {} "$MMI/node_rep.mmi" "$NNODE" "$FD/evidence" "$FASTA" "$WORK" "$NPAIR"
  echo "fold $f evidence count: $(ls "$FD/evidence"/*.npz 2>/dev/null | wc -l)"
done
echo "ALL FOLDS BUILT"
