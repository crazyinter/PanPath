#!/usr/bin/env python3
"""对比真实/模拟命中节点的分区构成、reads 集中度与 identity。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[3])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable project root ---

import gzip
from pathlib import Path

import numpy as np

G = _ROOT
ROOT = (_WORK / "panpath_anchor")

# node -> partition
node_part = {}
with gzip.open(G / "data/03_processed/anchor_308/anchor_mapping.csv.gz", "rt") as fh:
    header = fh.readline()
    for line in fh:
        p = line.split(",")
        node_part[int(p[3])] = p[4].strip()
PARTS = ["persistent", "shell", "cloud"]


def part_dist(nodes):
    c = {k: 0 for k in PARTS}
    for n in nodes:
        c[node_part.get(n, "cloud")] += 1
    return c


gid = "562.100023"
real = np.load(ROOT / f"pilot/{gid}/node_evidence_minimap.npz")  # 模拟
# 重新生成真实命中集合
import subprocess
MM = "/root/miniforge3/envs/panpath-graph/bin/minimap2"
sub = ROOT / "real_reads" / f"{gid}.300k.fastq"
proc = subprocess.run([MM, "-t", "4", "-N", "30", "--secondary=yes",
                       str(ROOT / "node_rep.mmi"), str(sub)],
                      capture_output=True, text=True)
best = {}
for line in proc.stdout.splitlines():
    p = line.split("\t")
    q = p[0]; m = int(p[9])
    if q not in best or m > best[q][1]:
        best[q] = (int(p[5].replace("node_", "")), m, int(p[10]))
real_nodes = set(v[0] for v in best.values())
sim_nodes = set(np.where(real["node_reads"] > 0)[0])

print("partition distribution (nodes):")
print("  real:", part_dist(real_nodes))
print("  sim :", part_dist(sim_nodes))

# reads 集中度：真实 top10 节点占比
nr = np.zeros(22319)
for q, (n, m, bl) in best.items():
    nr[n] += 1
order = np.argsort(nr)[::-1]
print("\nreal top-10 nodes by reads (partition, reads, share):")
tot = nr.sum()
for n in order[:10]:
    print(f"  node {n:5d} {node_part.get(n,'?'):10s} reads={int(nr[n]):6d} share={nr[n]/tot:.3f}")
print(f"top-10 share total: {nr[order[:10]].sum()/tot:.3f}")

# 真实命中 identity 分布
idents = [m / max(bl, 1) for q, (n, m, bl) in best.items()]
print(f"\nreal per-read identity: median={np.median(idents):.3f} p10={np.percentile(idents,10):.3f}")
