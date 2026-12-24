import json
import os
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Resolve the repository root: PANPATH_ROOT if set, otherwise three levels up
# from data/05_results/figures.
base = Path(os.environ.get("PANPATH_ROOT") or Path(__file__).resolve().parents[3])
with open(base / "data" / "04_external" / "bvbrc" / "selected_antibiotics.json") as f:
    cols = json.load(f)
with open(base / "data" / "05_results" / "wp16_stats" / "fixed_threshold_confusion.json") as f:
    cm = json.load(f)

rows = [(c, cm[c]["sensitivity"], cm[c]["specificity"], cm[c]["balanced_accuracy"]) for c in cols]
rows.sort(key=lambda r: r[3])
labels = [r[0].replace("/", "/\n") for r in rows]
sens = np.array([r[1] for r in rows])
spec = np.array([r[2] for r in rows])
bal = np.array([r[3] for r in rows])

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9,
    "axes.edgecolor": "#444444", "axes.linewidth": 0.8,
    "xtick.color": "#333333", "ytick.color": "#333333",
    "figure.facecolor": "white", "axes.facecolor": "white",
})

fig, ax = plt.subplots(figsize=(13.5, 6.8))
x = np.arange(len(rows))
w = 0.27
ax.bar(x - w, sens, w, label="Sensitivity", color="#2A9D8F", edgecolor="white", linewidth=0.4)
ax.bar(x, bal, w, label="Balanced accuracy", color="#264653", edgecolor="white", linewidth=0.4)
ax.bar(x + w, spec, w, label="Specificity", color="#E9C46A", edgecolor="white", linewidth=0.4)
ax.axhline(0.5, color="#999999", linewidth=0.8, linestyle="--")
ax.set_xticks(x)
ax.set_xticklabels(labels, rotation=90, fontsize=7.2)
ax.set_ylim(0, 1.02)
ax.set_ylabel("Score at fixed 0.5 threshold")
ax.set_title("Fixed-threshold operating characteristics across 33 phenotype columns",
             fontsize=11, pad=34)
ax.legend(frameon=False, ncol=3, loc="lower center", bbox_to_anchor=(0.5, 1.005))
for spine in ("top", "right"):
    ax.spines[spine].set_visible(False)
fig.tight_layout()
out = f"{base}\\data\\05_results\\figures\\fig4_fixed_threshold.png"
fig.savefig(out, dpi=200, bbox_inches="tight")
print("saved", out)
print("median sens", np.median(sens), "median spec", np.median(spec), "median bal", np.median(bal))
