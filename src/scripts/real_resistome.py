#!/usr/bin/env python3
"""真实样本第一层群落耐药组：命中节点中的 CARD AMR 家族，按家族汇总并标注归属。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import json
from pathlib import Path

import numpy as np

P = _ROOT
W6 = P / "data/05_results/wp6_mock"
W6R = P / "data/05_results/wp6_real"
families = json.load(open(P / "data/03_processed/clean_labels_308/acquired_amr_families.json"))
node_labels = np.load(P / "data/03_processed/clean_labels_308/acquired_amr_node_labels.npy")

bidx = np.load(W6 / "background_node_index.npz")
specific = bidx["bg_species"] == 0
d = np.load(P / "data/04_external/real_evidence/ERR10298189.npz")
g_reads = d["g_reads"]
hit = np.where(g_reads > 0)[0]

print(f"node_labels shape: {node_labels.shape}")
lab = node_labels[hit] if node_labels.shape[0] == 22319 else node_labels.T[hit]
# 每个家族在命中节点里的情况
resistome = []
for j, fam in enumerate(families):
    col = node_labels[:, j] if node_labels.shape[1] == len(families) else node_labels[j]
    nodes_j = hit[col[hit] > 0]
    if not len(nodes_j):
        continue
    sp_n = int(specific[nodes_j].sum())
    sh_n = int(len(nodes_j) - sp_n)
    reads = int(g_reads[nodes_j].sum())
    resistome.append({"family": fam, "nodes": int(len(nodes_j)),
                      "specific_nodes": sp_n, "shared_nodes": sh_n, "reads": reads})

resistome.sort(key=lambda r: -r["reads"])
json.dump(resistome, open(W6R / "real_resistome.json", "w"), indent=2)
print(f"\n=== 群落层耐药组（第一层，共 {len(resistome)} 个 AMR 家族）===")
print(f"{'AMR family':<38}{'nodes':>6}{'specific':>9}{'shared':>7}{'reads':>7}")
for r in resistome:
    print(f"{r['family']:<38}{r['nodes']:>6}{r['specific_nodes']:>9}{r['shared_nodes']:>7}{r['reads']:>7}")
