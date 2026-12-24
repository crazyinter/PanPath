#!/usr/bin/env python3
"""分析真节点与背景共享集合的关系，评估特异性节点/共享节点的命中规律。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

from pathlib import Path
import json
import numpy as np

EV = (_ROOT / "data/04_external/mock_evidence")
W6 = (_ROOT / "data/05_results/wp6_mock")
TRUTH = json.load(open(str(_ROOT / "data/04_external/mock_truth.json")))
bidx = np.load(W6 / "background_node_index.npz")
shared = set(np.where(bidx["bg_species"] > 0)[0])

pure = np.load(EV / "ecoli_1.npz")
true_nodes = set(np.where(pure["g_reads"] > 0)[0])
print(f"真节点 {len(true_nodes)}：落在共享集合={len(true_nodes & shared)}，"
      f"大肠杆菌特异性={len(true_nodes - shared)}")
print(f"全图 {22319}：共享={len(shared)}，特异性={22319-len(shared)}\n")

order = sorted(TRUTH, key=lambda t: -TRUTH[t]["ecoli_fraction"])
for tag in order:
    d = np.load(EV / f"{tag}.npz")
    hit = set(np.where(d["g_reads"] > 0)[0])
    sp_hit = hit - shared
    sh_hit = hit & shared
    sp_tp = sp_hit & true_nodes
    sh_tp = sh_hit & true_nodes
    print(f"{tag:>14} f={TRUTH[tag]['ecoli_fraction']:<6} "
          f"特异性节点命中={len(sp_hit):>4}(TP{len(sp_tp)}/FP{len(sp_hit-sp_tp)}) "
          f"共享节点命中={len(sh_hit):>4}(TP{len(sh_tp)}/FP{len(sh_hit-sh_tp)})")
