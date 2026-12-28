#!/usr/bin/env python3
"""Verify alignment using anchor 'family' field vs PyG node_id."""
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

node_family = {}
node_part = {}
with gzip.open(BASE / "data/03_processed/anchor_308/anchor_mapping.csv.gz",
               "rt") as fh:
    for r in csv.DictReader(fh):
        node = int(r["node"])
        node_family.setdefault(node, r["family"])
        node_part[node] = r["partition"]

match = 0
for node in range(g.num_nodes):
    if node_family.get(node) == g.node_id[node]:
        match += 1
print(f"family == pyg node_id: {match}/{g.num_nodes}")

part_map = {"persistent": None, "shell": None, "cloud": None}
# infer numeric mapping from co-occurrence
co = defaultdict(int)
for node in range(g.num_nodes):
    co[(g.partition_id[node].item(), node_part[node])] += 1
print("partition co-occurrence (pyg_num, anchor_str):", dict(co))
