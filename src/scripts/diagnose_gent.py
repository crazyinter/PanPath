#!/usr/bin/env python3
"""诊断目标株庆大耐药节点的锚定与归属。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import json
from pathlib import Path
import numpy as np

P = _ROOT
CL = P / "data/03_processed/clean_labels_308"
families = json.load(open(CL / "acquired_amr_families.json"))
node_lab = np.load(CL / "acquired_amr_node_labels.npy")
print("标签数组形状:", node_lab.shape)
# 找庆大相关列
gent_cols = [j for j, f in enumerate(families) if any(k in f.lower()
             for k in ["aminoglycoside", "aac", "aph", "ant(6)", "gentamicin"])]
for j in gent_cols:
    print(f"col {j}: {families[j]}")

pure = np.load(P / "data/04_external/mock_evidence/ecoli_1.npz")
probs = np.load(P / "data/05_results/wp6_mock/basm_probabilities.npz")
bidx = np.load(P / "data/05_results/wp6_mock/background_node_index.npz")
for j in gent_cols:
    nodes = np.where(node_lab[:, j] > 0)[0]
    hit = [i for i in nodes if pure["g_reads"][i] > 0]
    print(f"\n{families[j][:70]}: 该类节点{len(nodes)} 纯培养命中{len(hit)}")
    for i in hit:
        print(f"  node {i}: reads={pure['g_reads'][i]} ident={pure['g_ident'][i]:.3f} "
              f"bg_species={bidx['bg_species'][i]} q={probs['ecoli_1'][i]:.3f}")
