#!/bin/bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
# --- end portable project root ---

# 308 株基因图核心统计
set -e
RUN=$ROOT/graphs/gene_graph_308/ppanggolin_run
PART=$RUN/partitions

echo "=== 分区家族数 ==="
for f in persistent shell cloud; do
  echo "  $f: $(wc -l < "$PART/$f.txt")"
done

echo "=== 图节点/边数（解析 node-link JSON）==="
/root/miniforge3/envs/panpath-ml/bin/python - "$RUN/pangenomeGraph.json" <<'PY'
import json, sys, collections
with open(sys.argv[1]) as fh:
    g = json.load(fh)
nodes = g["nodes"]
links = g["links"]
print("  节点数:", len(nodes))
print("  边(links)数:", len(links))
parts = collections.Counter(n.get("partition") for n in nodes)
print("  JSON 分区核对:", dict(parts))
# 节点字段
print("  节点字段:", list(nodes[0].keys()))
PY
