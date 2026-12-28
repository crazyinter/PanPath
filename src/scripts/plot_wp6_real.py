#!/usr/bin/env python3
"""WP6.3 真实混合样本可视化：丰度准确性与表型热图（真实背景+真实目标 reads）。"""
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
FIG = G / "data/05_results/figures"
W6R = G / "data/05_results/wp6_real"
C_G, C_TP = "#2c7fb8", "#238b45"

res = json.load(open(W6R / "real_mix_analysis.json"))
res = sorted(res, key=lambda r: r["f_true"])
tags = [r["sample"] for r in res]
ftrue = np.array([r["f_true"] for r in res])
fest = np.array([r["f_est"] for r in res])
ABS = list(res[0]["antibiotics"].keys())

# ---- 图1：真实混合丰度估计 ----
fig, ax = plt.subplots(figsize=(6.2, 5.6))
ax.plot(ftrue, fest, "o-", color=C_G, ms=8, label="DLE estimates (real reads)")
ax.plot([0, 0.5], [0, 0.5], "--", color="#999", label="y = x (ideal)")
ax.set_xlabel("True E. coli fraction"); ax.set_ylabel("Estimated fraction")
ax.set_xlim(-0.01, 0.52); ax.set_ylim(-0.01, 0.52)
ax.legend(frameon=False); ax.spines[["top", "right"]].set_visible(False)
ax.set_title("Real-community abundance: estimates track truth closely")
fig.tight_layout(); fig.savefig(FIG / "wp6_real_abundance.png", dpi=200); plt.close(fig)

# ---- 图2：真实混合表型热图 ----
grid = np.full((len(res), len(ABS)), np.nan)
for i, r in enumerate(res):
    for j, ab in enumerate(ABS):
        c = r["antibiotics"][ab]["correct"]
        grid[i, j] = (1 if c == 1 else 0 if c == 0 else -1)
fig, ax = plt.subplots(figsize=(10, 5.4))
cmap = matplotlib.colors.ListedColormap(["#9ecae1", "#bdbdbd", C_TP])
ax.imshow(grid, cmap=cmap, vmin=-1, vmax=1, aspect="auto")
ax.set_xticks(range(len(ABS))); ax.set_xticklabels([a[:14] for a in ABS], rotation=45, ha="right")
ax.set_yticks(range(len(res)))
ax.set_yticklabels([f"{r['f_true']:g}" for r in res])
ax.set_xlabel("Antibiotic"); ax.set_ylabel("E. coli fraction")
for i in range(len(res)):
    for j in range(len(ABS)):
        v = grid[i, j]
        txt = "✓" if v == 1 else "✗" if v == 0 else "n/a"
        ax.text(j, i, txt, ha="center", va="center", color="white", fontsize=11)
judged = [c for r in res for c in r["antibiotics"].values() if c["correct"] is not None]
ax.set_title(f"Real-community phenotype calls ({sum(c['correct'] for c in judged)}/{len(judged)}; "
             "n/a = below detection)")
fig.tight_layout(); fig.savefig(FIG / "wp6_real_phenotype.png", dpi=200); plt.close(fig)
print("saved wp6_real_abundance.png, wp6_real_phenotype.png")
