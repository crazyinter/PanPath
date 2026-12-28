#!/usr/bin/env python3
"""PanPath 总体框架示意图 Figure 1。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

fig, ax = plt.subplots(figsize=(13, 6.2))
ax.set_xlim(0, 13)
ax.set_ylim(0, 7)
ax.axis("off")

C = ["#dbe9f6", "#e8f3e8", "#fdeede"]
E = ["#2c7fb8", "#3a8c3a", "#d95f0e"]


def card(x, title, edge, items, y=1.4, w=3.6, h=4.1):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.08,rounding_size=0.15",
                                fc="#fbfdff", ec=edge, lw=2))
    ax.add_patch(FancyBboxPatch((x, y+h-0.75), w, 0.75,
                                boxstyle="round,pad=0.08,rounding_size=0.15",
                                fc=edge, ec=edge))
    ax.text(x+w/2, y+h-0.38, title, ha="center", va="center",
            color="white", fontsize=12.5, weight="bold")
    for i, (t, sub) in enumerate(items):
        yy = y+h-1.35-i*0.72
        ax.add_patch(FancyBboxPatch((x+0.22, yy-0.26), w-0.44, 0.52,
                                    boxstyle="round,pad=0.03,rounding_size=0.08",
                                    fc=C[["#2c7fb8", "#3a8c3a", "#d95f0e"].index(edge)],
                                    ec="none"))
        ax.text(x+0.4, yy, t, ha="left", va="center", fontsize=9.5, weight="bold")
        ax.text(x+w-0.4, yy-0.02, sub, ha="right", va="center", fontsize=8,
                color="#444", style="italic")


card(0.5, "Module 1  Graph construction", "#2c7fb8",
     [("308 E. coli genomes", "assemblies"),
      ("minigraph sequence graph", "base-level"),
      ("PPanGGOLiN gene graph", "gene-level"),
      ("22,319 families / 3 partitions", "P-S-C"),
      ("Dual-scale pangenome", "shared nodes")])
card(4.7, "Module 2  Intelligent annotation", "#3a8c3a",
     [("Multimodal encoding", "ESM+kmer+stat"),
      ("R-PGAT message passing", "2 relations"),
      ("Haplotype hypergraph", "operon scale"),
      ("Robust co-occurrence", "Jaccard"),
      ("Functional labels", "AMR/VF/CAZy")])
card(8.9, "Module 3  Clinical inference", "#d95f0e",
     [("Metagenomic reads", "150 bp"),
      ("Representative index", "0.47 s/genome"),
      ("DLE two-layer evidence", "DLE / COA"),
      ("Depth normalization", "binomial"),
      ("Species-level phenotype", "33 antibiotics")])

for x in (4.15, 8.35):
    ax.add_patch(FancyArrowPatch((x, 3.45), (x+0.5, 3.45), arrowstyle="-|>",
                                 mutation_scale=22, lw=2.2, color="#333"))

# 底部贯穿：统一节点坐标
ax.add_patch(FancyBboxPatch((0.5, 0.45), 12.0, 0.6,
                            boxstyle="round,pad=0.05,rounding_size=0.1",
                            fc="#333a45", ec="none"))
ax.text(6.5, 0.75, "Unified node coordinates across all three modules",
        ha="center", va="center", color="white", fontsize=10.5, weight="bold")

# 顶部输入与输出
ax.text(2.3, 6.0, "Input", ha="center", fontsize=10, color="#555", weight="bold")
ax.text(10.7, 6.0, "Output: detection, abundance, resistance phenotype",
        ha="center", fontsize=10, color="#555", weight="bold")

plt.tight_layout()
out = str(_ROOT / "data/05_results/figures/panpath_framework.png")
plt.savefig(out, dpi=160, bbox_inches="tight")
print("saved", out)
