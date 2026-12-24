#!/usr/bin/env python3
"""验证特异性节点reads比例能否线性估计大肠杆菌丰度。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import json
from pathlib import Path
import numpy as np

P = _ROOT
EV = P / "data/04_external/mock_evidence"
W6 = P / "data/05_results/wp6_mock"
TRUTH = json.load(open(P / "data/04_external/mock_truth.json"))
bidx = np.load(W6 / "background_node_index.npz")
specific = bidx["bg_species"] == 0
TOTAL = 5_000_000

ratios = {}
for tag in sorted(TRUTH, key=lambda t: -TRUTH[t]["ecoli_fraction"]):
    d = np.load(EV / f"{tag}.npz")
    sp = float(np.sum(d["g_reads"][specific]))
    r = sp / TOTAL
    ratios[tag] = r
    print(f"{tag:>14} true={TRUTH[tag]['ecoli_fraction']:<7} 特异性reads比例={r:.4f}")

r_pure = ratios["ecoli_1"]
print("\n用纯培养校准后的丰度估计：")
for tag in ratios:
    est = min(ratios[tag] / r_pure, 1.0)
    true = TRUTH[tag]["ecoli_fraction"]
    print(f"{tag:>14} true={true:<7} est={est:.4f} 误差={abs(est-true):.4f}")
