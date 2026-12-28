#!/usr/bin/env bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
# --- end portable project root ---

# 对节点代表蛋白做 MMseqs2 同源聚类，供严格划分使用。
# 用法（WSL）：bash src/scripts/build_mmseqs_clusters.sh
set -euo pipefail

PROJECT=$ROOT
MMSEQS=/root/miniforge3/envs/panpath-graph/bin/mmseqs
PY=/root/miniforge3/envs/panpath-ml/bin/python
FEAT="$PROJECT/data/03_processed/features"
WORK="$PROJECT/data/03_processed/mmseqs"
mkdir -p "$WORK"

# 两列（node_id\tseq）→ 以节点整数索引为 id 的 FASTA
"$PY" - "$FEAT/representative_proteins.txt" "$WORK/rep_proteins.fasta" <<'PY'
import sys
src, dst = sys.argv[1], sys.argv[2]
with open(src) as fh, open(dst, "w") as out:
    for i, line in enumerate(fh):
        _, seq = line.rstrip("\n").split("\t")
        out.write(f">{i}\n{seq}\n")
PY

"$MMSEQS" easy-cluster \
  "$WORK/rep_proteins.fasta" \
  "$WORK/cluster" \
  "$WORK/tmp" \
  --min-seq-id 0.30 -c 0.80 --cov-mode 0 \
  >/dev/null 2>&1

echo "聚类数: $(wc -l < "$WORK/cluster_cluster.tsv")"
echo "输出: $WORK/cluster_cluster.tsv"
