#!/usr/bin/env python3
"""WP5 可视化：突变频率、机制优先融合的分组CV优势。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable project root ---

import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

G = _ROOT
FIG = G / "data/05_results/figures"
RES = G / "data/05_results/wp5_mutation"
FIG.mkdir(parents=True, exist_ok=True)
C_G, C_L, C_M, C_F = "#2c7fb8", "#bdbdbd", "#d95f0e", "#238b45"

# 已验证的分组CV结果
FINAL = [
    ("linear", 0.708, 0.615), ("graph", 0.842, 0.792),
    ("naive graph+mut", 0.870, 0.826), ("mutation only", 0.946, 0.916),
    ("mechanism-first fusion", 0.964, 0.942),
]
with open(RES / "wp5_fusion_final.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["features", "grouped_AUROC", "grouped_AUPRC"])
    w.writerows(FINAL)

# ---- 图1：分组CV对比 ----
names = [r[0] for r in FINAL]
au = [r[1] for r in FINAL]; ap = [r[2] for r in FINAL]
x = np.arange(len(names)); w = 0.38
fig, ax = plt.subplots(figsize=(10, 4.6))
b1 = ax.bar(x - w/2, au, w, label="AUROC", color=C_G)
b2 = ax.bar(x + w/2, ap, w, label="AUPRC", color=C_M)
ax.bar_label(b1, fmt="%.2f", fontsize=8, padding=1)
ax.bar_label(b2, fmt="%.2f", fontsize=8, padding=1)
ax.set_xticks(x); ax.set_xticklabels(names, rotation=15, fontsize=9)
ax.set_ylim(0.5, 1.02); ax.legend(frameon=False, fontsize=9)
ax.spines[["top", "right"]].set_visible(False)
ax.set_title("Ciprofloxacin prediction, ST-grouped 5-fold CV (unseen clones)", fontsize=11)
fig.tight_layout(); fig.savefig(FIG / "wp5_fusion.png", dpi=200, bbox_inches="tight")
plt.close(fig)

# ---- 图2：突变频率 R vs S ----
mf = np.load(str(_WORK / "panpath_anchor/mutation/pilot_mut_features.npz"), allow_pickle=True)
X, y, cols = mf["X"], mf["y"], list(mf["cols"])
fr = [X[y == 1, j].mean() for j in range(X.shape[1])]
fs = [X[y == 0, j].mean() for j in range(X.shape[1])]
x = np.arange(len(cols)); w = 0.38
fig, ax = plt.subplots(figsize=(9, 4.4))
b1 = ax.bar(x - w/2, fr, w, label="Resistant", color=C_M)
b2 = ax.bar(x + w/2, fs, w, label="Susceptible", color=C_L)
ax.bar_label(b1, fmt="%.2f", fontsize=8); ax.bar_label(b2, fmt="%.2f", fontsize=8)
ax.set_xticks(x); ax.set_xticklabels(cols, rotation=15, fontsize=8)
ax.set_ylabel("mutation frequency"); ax.set_ylim(0, 1.02)
ax.legend(frameon=False, fontsize=9); ax.spines[["top", "right"]].set_visible(False)
ax.set_title("Resistance mutations are strongly enriched in ciprofloxacin-R isolates", fontsize=11)
fig.tight_layout(); fig.savefig(FIG / "wp5_mut_freq.png", dpi=200, bbox_inches="tight")
plt.close(fig)

print("saved figures and final CSV")
for f in ["wp5_fusion.png", "wp5_mut_freq.png"]:
    print(f, (FIG / f).stat().st_size // 1024, "KB")
