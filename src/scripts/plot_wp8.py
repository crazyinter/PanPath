#!/usr/bin/env python3
"""WP8: DLE vs COA 归属对照图。"""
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

P = _ROOT
W6 = P/"data/05_results/wp6_mock"
W8 = P/"data/05_results/wp8_coa"
FIG = P/"data/05_results/figures"
dle = json.load(open(W6/"basm_results.json"))
coa = json.load(open(W8/"coa_results.json"))
dle_p = json.load(open(W6/"depth_normalized_inference.json"))
coa_p = json.load(open(W8/"coa_phenotype.json"))

samples = [r["sample"] for r in coa]
x = [r["f_true"] for r in coa]
def col(rows, k):
    m = {r["sample"]: r[k] for r in rows}
    return [m[s] for s in samples]

fig, axes = plt.subplots(1, 3, figsize=(15, 4.2))

ax = axes[0]
ax.plot(x, col(dle, "precision"), "o-", label="DLE precision", color="#2c7fb8")
ax.plot(x, col(dle, "recall"), "s--", label="DLE recall", color="#2c7fb8", alpha=0.6)
ax.plot(x, col(coa, "precision"), "o-", label="COA precision", color="#d95f0e")
ax.plot(x, col(coa, "recall"), "s--", label="COA recall", color="#d95f0e", alpha=0.6)
ax.set_xscale("symlog", linthresh=0.0015)
ax.set_xlabel("E. coli fraction")
ax.set_ylabel("Node-level score")
ax.set_title("(a) Precision / recall vs abundance")
ax.legend(fontsize=8)
ax.grid(alpha=0.3)

ax = axes[1]
ax.plot(col(dle, "recall"), col(dle, "precision"), "o-", label="DLE", color="#2c7fb8")
ax.plot(col(coa, "recall"), col(coa, "precision"), "s-", label="COA", color="#d95f0e")
for i, s in enumerate(samples):
    ax.annotate(f"{x[i]:g}", (col(coa, "recall")[i], col(coa, "precision")[i]),
                fontsize=7, xytext=(3, 3), textcoords="offset points")
ax.set_xlabel("Recall")
ax.set_ylabel("Precision")
ax.set_title("(b) Precision-recall trade-off")
ax.legend(fontsize=8)
ax.grid(alpha=0.3)

ax = axes[2]
def genta(rows):
    m = {r["sample"]: r["p"] for r in rows if r["antibiotic"] == "gentamicin"}
    return [m[s] for s in samples]
gx = [v for v in x if v >= 0.01]
gidx = [i for i, v in enumerate(x) if v >= 0.01]
ax.plot([x[i] for i in gidx], [genta(dle_p)[i] for i in gidx], "o-",
        label="DLE (29/30)", color="#2c7fb8")
ax.plot([x[i] for i in gidx], [genta(coa_p)[i] for i in gidx], "s-",
        label="COA (28/30)", color="#d95f0e")
ax.axhline(0.5, color="gray", ls=":", label="decision threshold")
ax.set_xscale("log")
ax.set_xlabel("E. coli fraction")
ax.set_ylabel("Gentamicin resistant prob.")
ax.set_title("(c) Weak-signal antibiotic: gentamicin")
ax.legend(fontsize=8)
ax.grid(alpha=0.3)

plt.tight_layout()
out = FIG/"wp8_coa_compare.png"
plt.savefig(out, dpi=150)
print("saved", out)
