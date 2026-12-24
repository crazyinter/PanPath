#!/usr/bin/env python3
"""为每个节点选一个代表 locus，输出 node->locus 映射与 locus 列表。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable project root ---

import csv
import gzip
import json
from collections import OrderedDict
from pathlib import Path

ANCHOR = (_ROOT / "data/03_processed/anchor_308")
OUTDIR = (_WORK / "panpath_anchor")

node_to_loci = OrderedDict()
node_partition = {}
with gzip.open(ANCHOR / "anchor_mapping.csv.gz", "rt") as fh:
    for row in csv.DictReader(fh):
        node = int(row["node"])
        if node not in node_to_loci:
            node_to_loci[node] = []
            node_partition[node] = row["partition"]
        node_to_loci[node].append(row["locus"])

# 代表 locus：每个节点取第一个（来自首个携带该家族的基因组）
node_rep = {node: loci[0] for node, loci in node_to_loci.items()}
print(f"nodes={len(node_rep)}")

with (OUTDIR / "node_rep_locus.json").open("w") as fh:
    json.dump({str(k): v for k, v in node_rep.items()}, fh)

with (OUTDIR / "node_rep_locus.txt").open("w") as fh:
    for locus in node_rep.values():
        fh.write(locus + "\n")

# 校验代表 locus 唯一
assert len(set(node_rep.values())) == len(node_rep), "duplicate representative locus!"
print("wrote node_rep_locus.json / .txt")
print("sample:", list(node_rep.items())[:3])
