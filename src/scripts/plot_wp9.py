#!/usr/bin/env python3
"""WP9 综合验证图：多 seed 稳健性、测序条件敏感性、检测限标定。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

G = _ROOT
W9 = G/"data/05_results/wp9_robust"
FIG = G/"data/05_results/figures"
ms = json.load(open(W9/"multiseed_cv.json"))
ss = json.load(open(W9/"sequencing_sensitivity.json"))
dl = json.load(open(W9/"detection_limit.json"))

fig, axes = plt.subplots(1, 3, figsize=(15, 4.3))

# (a) 多 seed
ax = axes[0]
seeds = [str(s["seed"]) for s in ms]
x = np.arange(len(ms))
ax.plot(x, [s["graph_AUPRC"] for s in ms], "o-", label="graph AUPRC", color="#2c7fb8", lw=2)
ax.plot(x, [s["linear_AUPRC"] for s in ms], "s-", label="linear AUPRC", color="#d95f0e", lw=2)
for i, s in enumerate(ms):
    n_ab = len(s.get("subset", [])) or 33
    ax.annotate(f'{s["wins"]}/{n_ab}', (i, s["graph_AUPRC"]), xytext=(0, 8),
                textcoords="offset points", ha="center", fontsize=8, color="#2c7fb8")
ax.set_xticks(x); ax.set_xticklabels(seeds, fontsize=8)
ax.set_ylim(0, 1.0)
ax.set_xlabel("Random seed"); ax.set_ylabel("Mean AUPRC")
ax.set_title("(a) Multi-seed grouped CV stability")
ax.legend(fontsize=8); ax.grid(alpha=0.3)

# (b) 测序敏感性热图
ax = axes[1]
errs = sorted(set(r["error_rate"] for r in ss))
lens = sorted(set(r["read_length"] for r in ss))
mat = np.zeros((len(errs), len(lens)))
for r in ss:
    mat[errs.index(r["error_rate"]), lens.index(r["read_length"])] = r["true_coverage"]
im = ax.imshow(mat, cmap="Blues", vmin=0.94, vmax=0.99, aspect="auto")
for i in range(len(errs)):
    for j in range(len(lens)):
        ax.text(j, i, f"{mat[i, j]:.3f}", ha="center", va="center", fontsize=9)
ax.set_xticks(range(len(lens))); ax.set_xticklabels([f"{L} bp" for L in lens])
ax.set_yticks(range(len(errs))); ax.set_yticklabels([f"e={e}" for e in errs])
ax.set_xlabel("Read length"); ax.set_ylabel("Error rate")
ax.set_title("(b) True-node coverage across conditions")
fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)

# (c) 检测限
ax = axes[2]
fr = [r["fraction"] for r in dl]
ax.plot(fr, [r["phenotype_correct"] for r in dl], "o-", color="#3a8c3a",
        label="phenotype correct (/6)")
ax.plot(fr, [r["node_precision"] for r in dl], "s--", color="#7a5195",
        label="node precision")
ax.axhline(5.5, color="gray", ls=":", lw=1)
ax.set_xscale("log")
ax.set_ylim(0, 6.4)
ax.set_xlabel("E. coli fraction")
ax.set_ylabel("Correct phenotype calls")
ax.set_title("(c) Detection limit calibration")
ax.legend(fontsize=8); ax.grid(alpha=0.3)

plt.tight_layout()
out = FIG/"wp9_robust_validation.png"
plt.savefig(out, dpi=150)
print("saved", out)
