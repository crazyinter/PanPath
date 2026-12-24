"""节点功能检索实验：同功能家族节点在表示空间是否聚拢（小样本稳健评估）。

对带清洗标签的节点，用节点表示做最近邻检索，统计最近邻/前 k 近邻命中
同家族的比例，对比 full / no_graph / esm_only 三种表示，跨种子聚合。
回答"图表示能否让功能相近的节点聚拢"，即对未标注节点的补全潜力。
"""
from __future__ import annotations
# --- portable work root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable work root ---

import json
from pathlib import Path

import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[2]
CLEAN = ROOT / "data/03_processed/clean_labels_308"
REPR_DIR = (_WORK / "panpath_anchor/node_repr")
RESULTS = ROOT / "data/05_results/wp3_pathB"

node_lab = np.hstack([
    np.load(CLEAN / "acquired_amr_node_labels.npy"),
    np.load(CLEAN / "acquired_vf_node_labels.npy")]).astype(int)

# 每节点的家族归属（取唯一正标签列；多标签节点用 frozenset）
def family_of(n):
    pos = tuple(np.where(node_lab[n] == 1)[0])
    return frozenset(pos)

fam_of = {n: family_of(n) for n in range(node_lab.shape[0])}
labeled = [n for n in range(node_lab.shape[0]) if len(fam_of[n]) > 0]

# 家族成员数，保留成员>=2 的家族以构成可检索对
fam_members = {}
for n in labeled:
    for f in fam_of[n]:
        fam_members.setdefault(f, []).append(n)
valid_fams = {f for f, m in fam_members.items() if len(m) >= 2}
nodes = [n for n in labeled if fam_of[n] & valid_fams]
print(f"带标签节点 {len(labeled)}；成员>=2 家族 {len(valid_fams)}；"
      f"纳入检索节点 {len(nodes)}")

def same_family(a, b):
    return len(fam_of[a] & fam_of[b]) > 0

def retrieval_accuracy(repr_h, ks=(1, 3, 5)):
    H = torch.nn.functional.normalize(repr_h[nodes], dim=1)
    sim = H @ H.t()
    sim.fill_diagonal_(-2.0)
    order = torch.argsort(sim, descending=True)
    out = {}
    for k in ks:
        hits = 0
        for i, n in enumerate(nodes):
            top = order[i, :k]
            if any(same_family(n, nodes[j]) for j in top.tolist()):
                hits += 1
        out[k] = hits / len(nodes)
    return out

variants = ["full", "no_graph", "esm_only"]
seeds = [11, 22, 33]
print("\n=== 功能检索命中率（mean ± std across seeds）===")
summary = {}
for v in variants:
    per_seed = []
    for s in seeds:
        repr_h = torch.load(REPR_DIR / f"{v}_seed{s}.pt")
        per_seed.append(retrieval_accuracy(repr_h))
    summary[v] = {k: [float(np.mean([p[k] for p in per_seed])),
                      float(np.std([p[k] for p in per_seed]))]
                  for k in (1, 3, 5)}
    line = "  ".join(f"R@{k}={summary[v][k][0]:.3f}" for k in (1, 3, 5))
    print(f"{v:10s} {line}")

json.dump(summary, open(RESULTS / "node_retrieval_summary.json", "w"), indent=2)
