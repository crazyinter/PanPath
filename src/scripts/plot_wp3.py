"""WP3 可视化：图 vs 线性的覆盖、分区、表型对比。"""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
BATCH = ROOT / "data/03_processed/holdout_batch"
FIG = ROOT / "data/05_results/figures"
FIG.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({"font.size": 11, "axes.spines.top": False,
                     "axes.spines.right": False})

# 读取批量覆盖
rows = list(csv.DictReader(open(BATCH / "batch_compare.csv")))
gid = [r["genome"].replace("GCF_", "").replace(".1", "") for r in rows]
x = np.arange(len(rows))
gc = [float(r["graph_cov"]) for r in rows]
lc = [float(r["linear_cov"]) for r in rows]

# 图1：整体覆盖
fig, ax = plt.subplots(figsize=(9, 4.5))
w = 0.38
ax.bar(x - w/2, gc, w, label="Graph pangenome (308)", color="#2c7fb8")
ax.bar(x + w/2, lc, w, label="Linear reference (MG1655)", color="#f03b20")
ax.set_ylim(0.6, 1.02); ax.set_ylabel("True-node coverage")
ax.set_xticks(x); ax.set_xticklabels(gid, rotation=30, ha="right", fontsize=9)
ax.legend(); ax.set_title("Reads anchoring: graph vs linear reference (7 holdouts)")
fig.tight_layout(); fig.savefig(FIG / "wp3_coverage.png", dpi=160)
plt.close(fig)

# 图2：分区分层（均值）
parts = ["persistent", "shell", "cloud"]
gpart = [np.mean([float(r[f"graph_{p}"]) for r in rows]) for p in parts]
lpart = [np.mean([float(r[f"linear_{p}"]) for r in rows]) for p in parts]
fig, ax = plt.subplots(figsize=(7.5, 4.5))
xp = np.arange(3)
ax.bar(xp - w/2, gpart, w, label="Graph", color="#2c7fb8")
ax.bar(xp + w/2, lpart, w, label="Linear", color="#f03b20")
ax.set_ylim(0, 1.05); ax.set_ylabel("Mean coverage")
ax.set_xticks(xp); ax.set_xticklabels(parts)
for i, v in enumerate(gpart):
    ax.text(i - w/2, v + 0.02, f"{v:.2f}", ha="center", fontsize=9)
for i, v in enumerate(lpart):
    ax.text(i + w/2, v + 0.02, f"{v:.2f}", ha="center", fontsize=9)
ax.legend(); ax.set_title("Coverage by partition: graph advantage is in accessory genes")
fig.tight_layout(); fig.savefig(FIG / "wp3_partition.png", dpi=160)
plt.close(fig)

# 图3：表型 recall/F1
pr = list(csv.DictReader(open(BATCH / "graph_vs_linear_phenotype.csv")))
metrics = ["R", "F1"]
gvals = [np.mean([float(r[f"graph_{m}"]) for r in pr]) for m in metrics]
lvals = [np.mean([float(r[f"linear_{m}"]) for r in pr]) for m in metrics]
fig, ax = plt.subplots(figsize=(7, 4.5))
xm = np.arange(2)
ax.bar(xm - w/2, gvals, w, label="Graph", color="#2c7fb8")
ax.bar(xm + w/2, lvals, w, label="Linear", color="#f03b20")
ax.set_ylim(0, 1.1); ax.set_ylabel("Mean across 7 holdouts")
ax.set_xticks(xm); ax.set_xticklabels(["Recall", "F1"])
for i, v in enumerate(gvals):
    ax.text(i - w/2, v + 0.02, f"{v:.3f}", ha="center", fontsize=9)
for i, v in enumerate(lvals):
    ax.text(i + w/2, v + 0.02, f"{v:.3f}", ha="center", fontsize=9)
ax.legend(); ax.set_title("Downstream phenotype inference: graph vs linear")
fig.tight_layout(); fig.savefig(FIG / "wp3_phenotype.png", dpi=160)
plt.close(fig)
print("saved:", sorted(p.name for p in FIG.glob("wp3_*.png")))
