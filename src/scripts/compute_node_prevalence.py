#!/usr/bin/env python3
"""从 anchor_mapping 计算每节点在308基因组中的出现比例与分区。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
import gzip
from pathlib import Path

import numpy as np

P = _ROOT
MAP = P / "data/03_processed/anchor_308/anchor_mapping.csv.gz"
N = 22319
genomes = [set() for _ in range(N)]
partition = [""] * N
all_genomes = set()
with gzip.open(MAP, "rt") as fh:
    for row in csv.DictReader(fh):
        node = int(row["node"])
        genomes[node].add(row["genome"])
        all_genomes.add(row["genome"])
        partition[node] = row["partition"]

n_genomes = len(all_genomes)
prevalence = np.array([len(g) / n_genomes for g in genomes], dtype=np.float32)
part_id = np.array([{"persistent": 0, "shell": 1, "cloud": 2}.get(x, 3)
                    for x in partition], dtype=np.int8)
out = P / "data/03_processed/anchor_308/node_prevalence.npz"
np.savez(out, prevalence=prevalence, partition=part_id)
print(f"genomes={n_genomes} nodes covered={np.sum(prevalence>0)}")
for name, idx in [("persistent", 0), ("shell", 1), ("cloud", 2)]:
    m = part_id == idx
    print(f"{name}: {m.sum()} nodes, prevalence中位={np.median(prevalence[m]):.3f}")
