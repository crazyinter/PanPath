# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BASE = str(_ROOT)
df = pd.read_csv(f"{BASE}/data/05_results/wp10_extension/external_validation.csv")

ABBR = {
    "amoxicillin/clavulanic acid": "AMC",
    "ampicillin": "AMP",
    "cefoxitin": "FOX",
    "ciprofloxacin": "CIP",
    "ertapenem": "ETP",
    "gentamicin": "GEN",
    "meropenem": "MEM",
    "piperacillin/tazobactam": "TZP",
}
order = list(ABBR.keys())
g = df[df.view == "graph"].set_index("antibiotic").loc[order]
l = df[df.view == "linear"].set_index("antibiotic").loc[order]
labels = [ABBR[a] for a in order]

x = np.arange(len(order))
w = 0.38
COLOR_G = "#2c6fbb"
COLOR_L = "#c0504d"
COLOR_IN = "#9bb8d3"

fig, axes = plt.subplots(1, 2, figsize=(13, 4.6))

# panel 1: graph vs linear external AUPRC
ax = axes[0]
ax.bar(x - w/2, g.auprc, w, label="Graph (external)", color=COLOR_G)
ax.bar(x + w/2, l.auprc, w, label="Linear (external)", color=COLOR_L)
ax.set_xticks(x)
ax.set_xticklabels(labels)
ax.set_ylim(0, 1.05)
ax.set_ylabel("AUPRC")
ax.set_title("Independent external cohort (Liverpool, n=762)")
ax.legend(frameon=False)
ax.grid(axis="y", alpha=0.3)

# panel 2: graph internal CV vs external AUPRC
ax = axes[1]
ax.bar(x - w/2, g.internal_auprc, w, label="Internal CV", color=COLOR_IN)
ax.bar(x + w/2, g.auprc, w, label="External", color=COLOR_G)
ax.set_xticks(x)
ax.set_xticklabels(labels)
ax.set_ylim(0, 1.05)
ax.set_ylabel("AUPRC")
ax.set_title("Graph model: internal CV vs external generalization")
ax.legend(frameon=False)
ax.grid(axis="y", alpha=0.3)

plt.tight_layout()
out = f"{BASE}/data/05_results/figures/wp10_external_validation.png"
plt.savefig(out, dpi=200, bbox_inches="tight")
print("saved", out)

# print mean summary
print("\nmean external AUPRC  graph=%.3f linear=%.3f" % (g.auprc.mean(), l.auprc.mean()))
print("mean external AUROC graph=%.3f linear=%.3f" % (g.auroc.mean(), l.auroc.mean()))
print("mean internal AUPRC graph=%.3f" % g.internal_auprc.mean())
