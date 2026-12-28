#!/usr/bin/env python3
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[3])
# --- end portable project root ---

import csv
import gzip
from pathlib import Path

import torch

BASE = _ROOT
g = torch.load(BASE / "data/03_processed/pangenome_pyg_308.pt",
               map_location="cpu", weights_only=False)
print("PYG node_id[:5]:", g.node_id[:5])
print("PYG partition_id[:5]:", list(g.partition_id[:5]))
print("PYG unique partition:", sorted(set(int(x) for x in g.partition_id)))

with gzip.open(BASE / "data/03_processed/anchor_308/anchor_mapping.csv.gz",
               "rt") as fh:
    reader = csv.DictReader(fh)
    print("\nANCHOR columns:", reader.fieldnames)
    rows = []
    for i, r in enumerate(reader):
        rows.append(r)
        if i < 5:
            print("ANCHOR row:", r)

# distinct nodes and their first locus
seen = {}
for r in rows:
    seen.setdefault(int(r["node"]), r["locus"])
print("\nfirst 5 anchor nodes:", list(seen.items())[:5])
print("distinct anchor nodes:", len(seen), "min", min(seen), "max", max(seen))
