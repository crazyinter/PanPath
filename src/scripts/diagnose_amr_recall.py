#!/usr/bin/env python3
"""诊断低丰度共享节点概率分布与AMR节点归属。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

from pathlib import Path
import json
import numpy as np

P = _ROOT
W6 = P / "data/05_results/wp6_mock"
bidx = np.load(W6 / "background_node_index.npz")
specific = bidx["bg_species"] == 0
probs = np.load(W6 / "basm_probabilities.npz")
pure = np.load(P / "data/04_external/mock_evidence/ecoli_1.npz")
true_nodes = set(np.where(pure["g_reads"] > 0)[0])
amr = np.load(P / "data/03_processed/clean_labels_308/acquired_amr_node_labels.npy")
amr_nodes = set(np.where(amr > 0)[0])

print("=== 真共享节点在各丰度的 q 分布 ===")
true_shared = [i for i in true_nodes if not specific[i]]
for tag in ["ecoli_0.01", "ecoli_0.001"]:
    q = probs[tag]
    qv = q[true_shared]
    print(f"{tag}: q中位={np.median(qv):.3f} q>0.5占比={np.mean(qv>0.5):.3f} "
          f"q>0.3占比={np.mean(qv>0.3):.3f}")

print("\n=== 已知AMR节点的特异性结构 ===")
amr_in_true = amr_nodes & true_nodes
print(f"纯培养命中的AMR节点={len(amr_in_true)}: 特异性={sum(specific[i] for i in amr_in_true)} "
      f"共享={sum(not specific[i] for i in amr_in_true)}")
for tag in ["ecoli_0.5", "ecoli_0.1", "ecoli_0.01", "ecoli_0.001", "ecoli_0"]:
    q = probs[tag]
    kept = [i for i in amr_in_true if q[i] >= 0.5]
    print(f"{tag:>14}: AMR节点召回 {len(kept)}/{len(amr_in_true)}")
