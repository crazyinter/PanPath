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
q = pd.read_csv(f"{BASE}/data/05_results/wp10_extension/nanopore_anchor_quality.csv")
p = pd.read_csv(f"{BASE}/data/05_results/wp10_extension/nanopore_predictions.csv")

q = q.sort_values("input_reads").reset_index(drop=True)
runs = q.run.tolist()
run_labels = [f"{r}\n({n} reads)" for r, n in zip(runs, q.input_reads)]

ABBR = {
    "amoxicillin/clavulanic acid": "AMC", "ampicillin": "AMP", "cefoxitin": "FOX",
    "ciprofloxacin": "CIP", "ertapenem": "ETP", "gentamicin": "GEN",
    "meropenem": "MEM", "piperacillin/tazobactam": "TZP",
}

fig, axes = plt.subplots(1, 2, figsize=(13.2, 4.8))

# left: nodes vs input reads (graph vs linear)
ax = axes[0]
ax.plot(q.input_reads, q.graph_nodes, "o-", color="#2c6fbb", label="Graph nodes", lw=2)
ax.plot(q.input_reads, q.linear_nodes, "s-", color="#c0504d", label="Linear nodes", lw=2)
ax.set_xscale("log")
ax.set_xlabel("Input nanopore reads (log scale)")
ax.set_ylabel("Anchored nodes")
ax.set_title("Anchored nodes vs sequencing depth (same E. coli sample)")
ax.set_xticks(q.input_reads)
ax.set_xticklabels([str(n) for n in q.input_reads])
ax.legend(frameon=False)
ax.grid(alpha=0.3)

# right: heatmap of graph probabilities (rows antibiotics, cols runs by depth)
ax = axes[1]
mat = np.zeros((len(ABBR), len(runs)))
for j, r in enumerate(runs):
    sub = p[p.run == r].set_index("antibiotic")
    for i, ab in enumerate(ABBR):
        mat[i, j] = sub.loc[ab, "graph_prob"]
# order rows by deepest-run probability
deep = mat[:, -1]
order = np.argsort(-deep)
mat = mat[order]
rowlabels = [list(ABBR.values())[i] for i in order]

im = ax.imshow(mat, aspect="auto", cmap="RdYlBu_r", vmin=0, vmax=1)
ax.set_xticks(range(len(runs)))
ax.set_xticklabels(run_labels, fontsize=9)
ax.set_yticks(range(len(ABBR)))
ax.set_yticklabels(rowlabels)
for i in range(mat.shape[0]):
    for j in range(mat.shape[1]):
        ax.text(j, i, f"{mat[i,j]:.2f}", ha="center", va="center", fontsize=8,
                color="white" if mat[i, j] > 0.6 or mat[i, j] < 0.15 else "black")
ax.set_title("Graph resistance probability vs depth (threshold 0.5)")
cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
cb.set_label("Probability")

plt.tight_layout()
out = f"{BASE}/data/05_results/figures/wp10_nanopore_convergence.png"
plt.savefig(out, dpi=200, bbox_inches="tight")
print("saved", out)
