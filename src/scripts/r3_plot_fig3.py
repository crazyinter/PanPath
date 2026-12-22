import glob
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.metrics import average_precision_score

base = r"G:\DoubaoData\chats\2026-12-17\PanPath"
files = sorted(glob.glob(os.path.join(base, "data", "05_results", "wp16_stats",
                                      "frozen_oof", "*.npz")))

records = []
for fp in files:
    d = np.load(fp, allow_pickle=True)
    name = str(d["antibiotic"])
    y = d["y"].astype(int)
    g = average_precision_score(y, d["graph"])
    l = average_precision_score(y, d["linear"])
    records.append((name, len(y), int(y.sum()), g, l))

# sort by sample size descending, matching the original layout
records.sort(key=lambda r: r[1], reverse=True)
names = [r[0] for r in records]
gp = [r[3] for r in records]
lp = [r[4] for r in records]

plt.rcParams.update({"figure.facecolor": "white", "axes.facecolor": "white",
                     "font.family": "DejaVu Sans"})
x = np.arange(len(names))
w = 0.4
fig, ax = plt.subplots(figsize=(15, 5))
ax.bar(x - w/2, gp, w, label="Expanded pangenome workflow", color="#2c7fb8")
ax.bar(x + w/2, lp, w, label="Single-reference (MG1655) workflow", color="#bdbdbd")
ax.set_xticks(x)
ax.set_xticklabels(names, rotation=75, fontsize=7, ha="right")
ax.set_ylabel("Average precision (AUPRC)")
ax.set_ylim(0, 1.02)
ax.legend(frameon=False, fontsize=10)
for sp in ("top", "right"):
    ax.spines[sp].set_visible(False)
ax.set_title("ST-grouped cross-validation average precision across 33 phenotype tasks",
             fontsize=12)
fig.tight_layout()
out = os.path.join(base, "data", "05_results", "figures", "wp4_33antibiotics.png")
fig.savefig(out, dpi=200, bbox_inches="tight")
print("saved", out)
print("macro graph", round(float(np.mean(gp)), 5),
      "macro linear", round(float(np.mean(lp)), 5),
      "diff", round(float(np.mean(gp) - np.mean(lp)), 5))
