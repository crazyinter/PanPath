#!/usr/bin/env python3
"""对照 minimap2 与 MMseqs 在同一株上的节点锚定结果。"""
# --- portable work root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[3])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable work root ---

import numpy as np
from pathlib import Path

ROOT = (_WORK / "panpath_anchor")
GID = "562.100023"

# minimap2：每条 read 取 matches 最高的命中
paf = ROOT / f"pilot/{GID}/node_hits.paf"
best = {}
mm_node_reads = {}
with paf.open() as fh:
    for line in fh:
        p = line.rstrip().split("\t")
        q = p[0]
        node = int(p[5].replace("node_", ""))
        matches = int(p[9])
        if q not in best or matches > best[q][1]:
            best[q] = (node, matches)
mm_nodes = set()
for q, (node, _) in best.items():
    mm_nodes.add(node)
    mm_node_reads[node] = mm_node_reads.get(node, 0) + 1

# MMseqs 证据
ev = np.load(ROOT / f"pilot/{GID}/graph/node_evidence.npz")
ms_nodes = set(int(i) for i in np.where(ev["node_reads"] > 0)[0])

inter = mm_nodes & ms_nodes
union = mm_nodes | ms_nodes
jacc = len(inter) / len(union)
print(f"minimap2 nodes={len(mm_nodes)}")
print(f"MMseqs nodes={len(ms_nodes)}")
print(f"intersection={len(inter)} union={len(union)} Jaccard={jacc:.4f}")
print(f"minimap2 precision vs MMseqs={len(inter)/len(mm_nodes):.4f}")
print(f"minimap2 recall vs MMseqs={len(inter)/len(ms_nodes):.4f}")

only_mm = mm_nodes - ms_nodes
only_ms = ms_nodes - mm_nodes
print(f"\nonly minimap2={len(only_mm)} only MMseqs={len(only_ms)}")
print("sample only minimap2:", sorted(only_mm)[:10])
print("sample only MMseqs:", sorted(only_ms)[:10])
