#!/usr/bin/env python3
"""WP4/WP5 全量可视化：33抗生素图vs线性、机制优先融合优势。"""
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
C_G, C_L, C_M, C_F = "#2c7fb8", "#bdbdbd", "#d95f0e", "#238b45"

# ---- 图1：33 抗生素 AUPRC 图 vs 线性（按样本量排序）----
rows = list(csv.DictReader(open(G / "data/05_results/wp4_full/full_grouped_cv.csv")))
abs_ = sorted({r["antibiotic"] for r in rows},
               key=lambda a: int(next(r["n"] for r in rows
                                      if r["antibiotic"] == a and r["view"] == "graph")),
               reverse=True)
gp = [float(next(r["auprc"] for r in rows if r["antibiotic"] == a
                 and r["view"] == "graph")) for a in abs_]
lp = [float(next(r["auprc"] for r in rows if r["antibiotic"] == a
                 and r["view"] == "linear")) for a in abs_]
x = np.arange(len(abs_)); w = 0.4
fig, ax = plt.subplots(figsize=(15, 5))
ax.bar(x - w/2, gp, w, label="Graph pangenome", color=C_G)
ax.bar(x + w/2, lp, w, label="Linear MG1655", color=C_L)
ax.set_xticks(x); ax.set_xticklabels(abs_, rotation=75, fontsize=7, ha="right")
ax.set_ylabel("AUPRC"); ax.set_ylim(0, 1.02); ax.legend(frameon=False, fontsize=10)
ax.spines[["top", "right"]].set_visible(False)
ax.set_title("ST-grouped AUPRC across 33 antibiotics: graph wins 33/33 (mean +0.216)",
             fontsize=12)
fig.tight_layout(); fig.savefig(FIG / "wp4_33antibiotics.png", dpi=200, bbox_inches="tight")
plt.close(fig)

# ---- 图2：WP5 全量三模型 ----
frows = list(csv.DictReader(open(G / "data/05_results/wp5_mutation/wp5_full_fusion.csv")))
names = [r["features"] for r in frows]
au = [float(r["AUROC"]) for r in frows]; ap = [float(r["AUPRC"]) for r in frows]
x = np.arange(len(names)); w = 0.38
fig, ax = plt.subplots(figsize=(9, 4.8))
b1 = ax.bar(x - w/2, au, w, label="AUROC", color=C_G)
b2 = ax.bar(x + w/2, ap, w, label="AUPRC", color=C_M)
ax.bar_label(b1, fmt="%.3f", fontsize=9); ax.bar_label(b2, fmt="%.3f", fontsize=9)
ax.set_xticks(x); ax.set_xticklabels(names, fontsize=10)
ax.set_ylim(0.7, 1.02); ax.legend(frameon=False); ax.spines[["top", "right"]].set_visible(False)
ax.set_title("Ciprofloxacin on full cohort (n=7966), ST-grouped CV", fontsize=12)
fig.tight_layout(); fig.savefig(FIG / "wp5_full_fusion.png", dpi=200, bbox_inches="tight")
plt.close(fig)

print("saved figures:")
for f in ["wp4_33antibiotics.png", "wp5_full_fusion.png"]:
    print(f, (FIG / f).stat().st_size // 1024, "KB")
