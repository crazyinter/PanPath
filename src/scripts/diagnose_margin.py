#!/usr/bin/env python3
"""验证共享节点上 identity margin 对 TP/FP 的区分能力。"""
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
bg_ident = bidx["bg_ident"]
pure = np.load(EV / "ecoli_1.npz")
true_nodes = set(np.where(pure["g_reads"] > 0)[0])

tp_margin, fp_margin = [], []
for tag in sorted(TRUTH):
    if tag == "ecoli_1":
        continue
    d = np.load(EV / f"{tag}.npz")
    hit = np.where(d["g_reads"] > 0)[0]
    for i in hit:
        if i not in shared:
            continue
        margin = float(d["g_ident"][i]) - float(bg_ident[i])
        (tp_margin if i in true_nodes else fp_margin).append(margin)

tp_margin, fp_margin = np.array(tp_margin), np.array(fp_margin)
print("共享节点 identity margin (sample_ident - bg_ident):")
print(f"TP n={len(tp_margin)}: 中位={np.median(tp_margin):.4f} "
      f"5%={np.percentile(tp_margin,5):.4f} 95%={np.percentile(tp_margin,95):.4f}")
print(f"FP n={len(fp_margin)}: 中位={np.median(fp_margin):.4f} "
 f"5%={np.percentile(fp_margin,5):.4f} 95%={np.percentile(fp_margin,95):.4f}")
for thr in [0.0, 0.02, 0.05, 0.08, 0.1]:
    print(f"margin>{thr}: 保留TP={np.mean(tp_margin>thr):.3f} "
          f"误留FP={np.mean(fp_margin>thr):.3f}")
