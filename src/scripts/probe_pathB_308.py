"""路径 B 数据探查：样本级（基因组级）表型标签分布 + holdout reads 锚定节点。

样本标签 = 该基因组全部真实节点 functional_labels 逐列 OR（15 类）。
holdout 成员 = 从批量 m8 重新解析的 reads 锚定节点（leave-self，跨株）。
"""
from __future__ import annotations
# --- portable work root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable work root ---

import csv
import gzip
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
PROC = ROOT / "data/03_processed"
ANCHOR = PROC / "anchor_308"
FEAT = PROC / "features_308"
BATCH = (_WORK / "panpath_anchor/batch")

HOLDOUTS = ["GCF_051521945.1", "GCF_055393375.1", "GCF_055661385.1",
            "GCF_059719305.1", "GCF_060345225.1", "GCF_988230075.1",
            "GCF_988243485.1"]

node_labels = np.load(FEAT / "functional_labels.npy")
label_names = json.load(open(FEAT / "functional_label_names.json"))
ncls = node_labels.shape[1]

genome_to_nodes: dict[str, set] = {}
locus_to_genome: dict[str, str] = {}
with gzip.open(ANCHOR / "anchor_mapping.csv.gz", "rt") as fh:
    for row in csv.DictReader(fh):
        n = int(row["node"])
        genome_to_nodes.setdefault(row["genome"], set()).add(n)
        locus_to_genome[row["locus"]] = row["genome"]

locus_to_node = json.load(open(ANCHOR / "locus_to_node.json"))

print(f"基因组总数 {len(genome_to_nodes)}，节点数 {node_labels.shape[0]}，类数 {ncls}")

# 每基因组样本标签
genome_list = sorted(genome_to_nodes)
sample_y = np.zeros((len(genome_list), ncls), dtype=int)
for gi, g in enumerate(genome_list):
    nodes = np.array(sorted(genome_to_nodes[g]))
    sample_y[gi] = (node_labels[nodes] == 1).any(axis=0).astype(int)

print("\n=== 样本级标签分布（全 308 基因组）===")
print(f"{'class':28s} {'#pos_genome':>11s} {'#holdout_pos':>13s}")
holdout_idx = {g: genome_list.index(g) for g in HOLDOUTS}
for j, name in enumerate(label_names):
    npos = int((sample_y[:, j] == 1).sum())
    nho = int(sum(sample_y[holdout_idx[g], j] for g in HOLDOUTS))
    print(f"{name:28s} {npos:11d} {nho:13d}")

# 每个基因组带标签的类数
nlabels_per = sample_y.sum(axis=1)
print("\n每基因组正标签类数分布：",
      {k: int((nlabels_per == k).sum()) for k in sorted(set(nlabels_per))})

print("\n=== holdout reads 锚定节点（leave-self 解析 m8）===")
for g in HOLDOUTS:
    m8 = BATCH / g / "graph/h.m8"
    anchored = set()
    for line in open(m8):
        q, t, bits = line.rstrip().split("\t")
        if locus_to_genome.get(t) == g:  # leave-self
            continue
        if t in locus_to_node:
            anchored.add(locus_to_node[t])
    true = genome_to_nodes[g]
    print(f"{g}: 真实节点 {len(true):5d} 锚定 {len(anchored):5d} "
          f"交集 {len(anchored & true):5d} 锚定额外 {len(anchored - true):4d}")
