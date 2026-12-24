#!/usr/bin/env python3
"""Verify pangenome_pyg_308 node order matches anchor_mapping node ids."""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[3])
# --- end portable project root ---

import csv
import gzip
from collections import defaultdict
from pathlib import Path

import torch

BASE = _ROOT
g = torch.load(BASE / "data/03_processed/pangenome_pyg_308.pt",
               map_location="cpu", weights_only=False)

node_loci = defaultdict(list)
node_part = {}
with gzip.open(BASE / "data/03_processed/anchor_308/anchor_mapping.csv.gz",
               "rt") as fh:
    for r in csv.DictReader(fh):
        node_loci[int(r["node"])].append(r["locus"])
        node_part[int(r["node"])] = r["partition"]

print("pyg nodes:", g.num_nodes, "anchor nodes:", len(node_loci))
match = 0
checked = 0
for node in range(g.num_nodes):
    pyg_id = g.node_id[node]
    if node not in node_loci:
        continue
    checked += 1
    # node_id looks like GCF_..._CDS_4263; anchor locus uses the same token
    if pyg_id in node_loci[node]:
        match += 1
print(f"node_id present in anchor locus set: {match}/{checked}")

# partition alignment on a sample
part_ok = sum(1 for n in range(g.num_nodes)
               if n in node_part and g.partition_id[n] == node_part[n])
print("partition matches:", part_ok, "/", g.num_nodes)
