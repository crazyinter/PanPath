#!/usr/bin/env python3
"""WP6 mock 群落综合可视化：检测/丰度、节点归属、表型推理、节点结构。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

G = _ROOT
FIG = G / "data/05_results/figures"
W6 = G / "data/05_results/wp6_mock"
C_G, C_FP, C_TP, C_M = "#2c7fb8", "#d7301f", "#238b45", "#d95f0e"
frac = json.load(open(W6 / "fractional_attribution.json"))
tags = sorted(frac, key=lambda t: frac[t]["f_true"])
ftrue = np.array([frac[t]["f_true"] for t in tags])
fest = np.array([frac[t]["f_est"] for t in tags])

# ---- 图1：丰度线性（log-log）----
fig, ax = plt.subplots(figsize=(6.2, 5.6))
pos = ftrue > 0
ax.loglog(ftrue[pos], fest[pos], "o-", color=C_G, ms=8, label="E. coli estimates")
ax.loglog([1e-4, 1], [1e-4, 1], "--", color="#999", label="y = x (ideal)")
ax.set_xlabel("True E. coli fraction"); ax.set_ylabel("Estimated fraction")
ax.set_xlim(8e-4, 1.2); ax.set_ylim(8e-4, 1.2)
ax.legend(frameon=False); ax.spines[["top", "right"]].set_visible(False)
ax.set_title("Species-specific reads give linear abundance (error <= 0.0007)")
fig.tight_layout(); fig.savefig(FIG / "wp6_abundance.png", dpi=200); plt.close(fig)

# ---- 图2：节点 FP 基线 vs DLE ----
base = {r["sample"]: r for r in csv.DictReader(open(W6 / "mock_baseline.csv"))
        if r["view"] == "graph"}
dle = {r["sample"]: r for r in json.load(open(W6 / "basm_results.json"))}
x = np.arange(len(tags)); w = 0.38
fig, ax = plt.subplots(figsize=(11, 5))
b_fp = [int(base[t]["FP"]) for t in tags]; d_fp = [int(dle[t]["FP"]) for t in tags]
ax.bar(x - w/2, b_fp, w, label="Baseline (no filter)", color=C_FP)
ax.bar(x + w/2, d_fp, w, label="DLE attribution", color=C_G)
ax.set_xticks(x); ax.set_xticklabels([f"{frac[t]['f_true']:g}" for t in tags])
ax.set_xlabel("E. coli fraction"); ax.set_ylabel("False-positive nodes")
ax.legend(frameon=False); ax.spines[["top", "right"]].set_visible(False)
ax.set_title("Background-aware attribution removes ~90% false nodes")
fig.tight_layout(); fig.savefig(FIG / "wp6_fp.png", dpi=200); plt.close(fig)

# ---- 图3：表型热图 ----
inf = json.load(open(W6 / "depth_normalized_inference.json"))
ABS = sorted({r["antibiotic"] for r in inf})
grid = np.full((len(tags), len(ABS)), np.nan)
for r in inf:
    i = tags.index(r["sample"]); j = ABS.index(r["antibiotic"])
    grid[i, j] = (1 if r["correct"] == 1 else 0 if r["correct"] == 0 else -1)
fig, ax = plt.subplots(figsize=(10, 5.4))
cmap = matplotlib.colors.ListedColormap(["#9ecae1", "#bdbdbd", C_TP])
ax.imshow(grid, cmap=cmap, vmin=-1, vmax=1, aspect="auto")
ax.set_xticks(range(len(ABS))); ax.set_xticklabels([a[:14] for a in ABS], rotation=45, ha="right")
ax.set_yticks(range(len(tags))); ax.set_yticklabels([f"{frac[t]['f_true']:g}" for t in tags])
ax.set_xlabel("Antibiotic"); ax.set_ylabel("E. coli fraction")
for i in range(len(tags)):
    for j in range(len(ABS)):
        v = grid[i, j]
        txt = "✓" if v == 1 else "✗" if v == 0 else "n/a"
        ax.text(j, i, txt, ha="center", va="center", color="white", fontsize=11)
ax.set_title("Phenotype calls (29/30 correct; n/a = E. coli below detection)")
fig.tight_layout(); fig.savefig(FIG / "wp6_phenotype.png", dpi=200); plt.close(fig)

# ---- 图4：特异性 vs 共享节点的 FP 结构 ----
bidx = np.load(W6 / "background_node_index.npz")
n_shared = int((bidx["bg_species"] > 0).sum())
fig, ax = plt.subplots(figsize=(6.4, 4.8))
ax.bar(["E. coli-specific", "Shared/taxonomically ambiguous"],
       [22319 - n_shared, n_shared], color=[C_TP, C_M])
ax.set_ylabel("Nodes"); ax.spines[["top", "right"]].set_visible(False)
ax.set_title(f"Node structure: {22319-n_shared} specific vs {n_shared} shared")
fig.tight_layout(); fig.savefig(FIG / "wp6_structure.png", dpi=200); plt.close(fig)

print("saved:", [f.name for f in FIG.glob("wp6_*.png")])
