#!/usr/bin/env python3
"""WP3.5 可视化：分组CV性能、覆盖优势、可解释性富集。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

G = _ROOT
FIG = G / "data/05_results/figures"
FIG.mkdir(parents=True, exist_ok=True)
C_G, C_L = "#2c7fb8", "#bdbdbd"

# 短标签
SHORT = {
    "ciprofloxacin": "cipro", "ceftazidime": "ceftaz", "gentamicin": "genta",
    "ampicillin": "amp", "trimethoprim/sulfamethoxazole": "TMP/SMX",
    "meropenem": "mero",
}

# ---- 图1：分组 CV 性能 ----
rows = list(csv.DictReader(open(G / "data/05_results/wp3_ast/ast_grouped_vs_random_cv.csv")))
abs_order = []
for r in rows:
    if r["antibiotic"] not in abs_order:
        abs_order.append(r["antibiotic"])
labels = [SHORT[a] for a in abs_order]
x = np.arange(len(labels)); w = 0.35

fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
for ax, metric, title in zip(axes, ["auroc", "auprc"], ["AUROC", "AUPRC"]):
    gv = [float(next(r[metric] for r in rows if r["antibiotic"] == a
                     and r["view"] == "graph" and r["cv"] == "grouped_ST")) for a in abs_order]
    lv = [float(next(r[metric] for r in rows if r["antibiotic"] == a
                     and r["view"] == "linear" and r["cv"] == "grouped_ST")) for a in abs_order]
    b1 = ax.bar(x - w/2, gv, w, label="Graph pangenome", color=C_G)
    b2 = ax.bar(x + w/2, lv, w, label="Linear MG1655", color=C_L)
    ax.bar_label(b1, fmt="%.2f", fontsize=7, padding=1)
    ax.bar_label(b2, fmt="%.2f", fontsize=7, padding=1)
    ax.set_xticks(x); ax.set_xticklabels(labels, rotation=20, fontsize=9)
    ax.set_ylim(0, 1.02); ax.set_title(title, fontsize=11)
    ax.legend(fontsize=8, frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
fig.suptitle("Real AST prediction, ST-grouped 5-fold CV (generalization to unseen clones)", fontsize=12)
fig.tight_layout()
fig.savefig(FIG / "wp35_grouped_cv.png", dpi=200, bbox_inches="tight")
plt.close(fig)

# ---- 图2：覆盖优势 ----
d = np.load(G / "data/04_external/bvbrc/ast_features.npz", allow_pickle=True)
g_per = d["Xg_pres"].sum(1); l_per = d["Xl_pres"].sum(1)
g_uniq = int((d["Xg_pres"].sum(0) > 0).sum()); l_uniq = int((d["Xl_pres"].sum(0) > 0).sum())

fig, axes = plt.subplots(1, 2, figsize=(11, 4.4))
ax = axes[0]
ax.hist(g_per, bins=30, color=C_G, alpha=0.85, label=f"graph (mean {g_per.mean():.0f})")
ax.hist(l_per, bins=30, color=C_L, alpha=0.9, label=f"linear (mean {l_per.mean():.0f})")
ax.set_xlabel("nodes detected per genome"); ax.set_ylabel("genomes")
ax.legend(fontsize=9, frameon=False); ax.spines[["top", "right"]].set_visible(False)
ax.set_title("Per-genome node evidence", fontsize=11)

ax = axes[1]
b = ax.bar(["graph", "linear"], [g_uniq, l_uniq], color=[C_G, C_L], width=0.55)
ax.bar_label(b, fontsize=10)
ax.set_ylabel("distinct nodes covered across cohort")
ax.set_title("Cohort-wide gene-space reach", fontsize=11)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(FIG / "wp35_coverage.png", dpi=200, bbox_inches="tight")
plt.close(fig)

# ---- 图3：可解释性富集 ----
import json
interp = json.load(open(G / "data/05_results/wp3_ast/ast_interpretation.json"))
fig, ax = plt.subplots(figsize=(9, 4.4))
names = [SHORT[a] for a in abs_order]
enr = [interp[a]["enrichment_x"] for a in abs_order]
b = ax.bar(names, enr, color=C_G, width=0.6)
ax.bar_label(b, fmt="%.0fx", fontsize=9)
ax.set_ylabel("enrichment of known AMR nodes in top-50")
ax.set_title("Model coefficients recover known resistance genes (vs random expectation)", fontsize=11)
ax.spines[["top", "right"]].set_visible(False)
plt.xticks(rotation=20, fontsize=9)
fig.tight_layout()
fig.savefig(FIG / "wp35_interpretation.png", dpi=200, bbox_inches="tight")
plt.close(fig)

print("saved 3 figures to", FIG)
for f in ["wp35_grouped_cv.png", "wp35_coverage.png", "wp35_interpretation.png"]:
    p = FIG / f
    print(f, p.stat().st_size // 1024, "KB")
