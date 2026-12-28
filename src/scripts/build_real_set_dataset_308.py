"""构建 308 真实标签 RGP 集合数据集：成员节点 CARD/VFDB 标签聚合。

逐列聚合：任一成员=1 → 集合 1；否则若有成员未观测(-1) → 集合 -1（保守）；
全部成员观测为 0 → 集合 0。spot 分组沿用，防泄漏。
用法（WSL panpath-ml）：python src/scripts/build_real_set_dataset_308.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

import collections

import numpy as np
import torch

PROC = PROJECT_ROOT / "data/03_processed"
run = PROJECT_ROOT / "graphs/gene_graph_308/ppanggolin_run"

rgp_fam = collections.defaultdict(list)
with open(run / "rgp_families.tsv") as fh:
    next(fh)
    for line in fh:
        r, f = line.rstrip().split("\t")
        rgp_fam[r].append(f)

spot_of = {}
with open(run / "spots.tsv") as fh:
    next(fh)
    for line in fh:
        spot, r = line.rstrip().split("\t")
        spot_of[r] = spot

data = torch.load(PROC / "pangenome_pyg_308.pt", weights_only=False)
n2i = {nid: i for i, nid in enumerate(data.node_id)}
node_labels = np.load(PROC / "features_308/functional_labels.npy")
label_names = json.load(open(PROC / "features_308/functional_label_names.json"))

samples = []
for rgp, fams in rgp_fam.items():
    members = [n2i[f] for f in fams if f in n2i]
    if not members:
        continue
    sub = node_labels[members]
    vec = []
    for j in range(sub.shape[1]):
        col = sub[:, j]
        if (col == 1).any():
            vec.append(1)
        elif (col == -1).any():
            vec.append(-1)
        else:
            vec.append(0)
    samples.append({"rgp": rgp, "members": members, "label": vec,
                    "spot": spot_of.get(rgp, f"_solo_{rgp}")})

out = PROC / "set_dataset_308_real"
out.mkdir(parents=True, exist_ok=True)
torch.save(samples, out / "rgp_sets.pt")
json.dump(label_names, open(out / "set_label_names.json", "w"),
          ensure_ascii=False, indent=2)

print(f"RGP 总数 {len(samples)}")
print(f"{'label':28s} {'明确RGP':>8s} {'正样本':>8s}")
for j, name in enumerate(label_names):
    observed = sum(1 for s in samples if s["label"][j] != -1)
    pos = sum(1 for s in samples if s["label"][j] == 1)
    print(f"{name:28s} {observed:8d} {pos:8d}")
