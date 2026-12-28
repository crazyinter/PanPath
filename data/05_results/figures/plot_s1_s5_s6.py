"""Generate the three main-text figures for S1, S5 and S6 from the validated
result JSONs. S1 carries bootstrap intervals; S5 shows the twenty random
subsets as box-and-whisker distributions with the greedy score overlaid; S6
uses the strict per-fold inductive S6b results. DejaVu Sans, muted palette,
white background, top/right spines removed, 200 dpi.
"""
import json
import os
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Resolve the repository root: PANPATH_ROOT if set, otherwise three levels up
# from data/05_results/figures.
BASE = Path(os.environ.get("PANPATH_ROOT") or Path(__file__).resolve().parents[3])
FIG = BASE / "data" / "05_results" / "figures"

C_P, C_S, C_C = "#264653", "#2A9D8F", "#E9C46A"
C_ACCENT, C_GREY, C_GREEN = "#E76F51", "#6C757D", "#8AB17D"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9,
    "axes.edgecolor": "#444444", "axes.linewidth": 0.8,
    "xtick.color": "#333333", "ytick.color": "#333333",
    "figure.facecolor": "white", "axes.facecolor": "white",
})


def clean(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


# ---------------------------------------------------------------- Fig 3: S1
s1 = json.loads((BASE / "data/05_results/wp19_scaling/s1_scaling_full.json").read_text())
s1u = json.loads((BASE / "data/05_results/wp19_scaling/s1_uncertainty.json").read_text())
fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.1))

# (a) discrete partitions with bootstrap 95% intervals
ax = axes[0]
sets = ["persistent", "persistent_shell", "all"]
labs = ["Persistent", "Persistent\n+ shell", "All\npartitions"]
vals = [s1[s]["macro_ap"] for s in sets]
ci = [s1u[s]["macro_ci"] for s in sets]
yerr = np.array([[v - c[0] for v, c in zip(vals, ci)],
                 [c[1] - v for v, c in zip(vals, ci)]])
bars = ax.bar(np.arange(3), vals, 0.62, color=[C_P, C_S, C_ACCENT],
              edgecolor="white", linewidth=0.5, yerr=yerr, capsize=3,
              error_kw=dict(ecolor=C_GREY, elinewidth=0.9))
for b, v in zip(bars, vals):
    ax.text(b.get_x() + b.get_width() / 2, v + 0.022, f"{v:.3f}",
            ha="center", fontsize=8.5)
ax.annotate("", xy=(1, vals[1] + 0.06), xytext=(0, vals[0] + 0.06),
            arrowprops=dict(arrowstyle="->", color=C_GREY, lw=0.9))
ax.text(0.5, vals[1] + 0.085, "+0.269", ha="center", fontsize=8, color=C_GREY)
ax.text(2, vals[2] + 0.05, "+0.015", ha="center", fontsize=8, color=C_GREY)
ax.set_xticks(np.arange(3)); ax.set_xticklabels(labs, fontsize=8.2)
ax.set_ylim(0, 0.98); ax.set_ylabel("Macro average precision")
ax.set_title("a  Partition scaling (95% CI)", fontsize=9.5, loc="left",
             fontweight="bold")
clean(ax)

# (b) prevalence learning curve
ax = axes[1]
prevs = [5, 10, 20, 30, 40, 50, 60, 70, 80, 90]
pvals = [s1[f"prev_{p:02d}"]["macro_ap"] for p in prevs]
ax.plot(prevs, pvals, "-o", ms=4.5, lw=1.4, color=C_P, label="Prevalence ranked")
ax.axvspan(30, 40, color=C_S, alpha=0.15)
ax.text(35, 0.50, "saturation\n30–40%", ha="center", fontsize=7.6, color=C_S)
ax.set_xlabel("Prevalence threshold (% of nodes)")
ax.set_ylim(0.4, 0.85); ax.set_ylabel("Macro average precision")
ax.set_title("b  Prevalence learning curve", fontsize=9.5, loc="left",
             fontweight="bold")
clean(ax)

# (c) random vs prevalence at matched node fractions
ax = axes[2]
fracs = [10, 25, 50, 75]
rmean = [np.mean([s1[f"rand_s{s}_{f}"]["macro_ap"] for s in range(3)]) for f in fracs]
rmin = [np.min([s1[f"rand_s{s}_{f}"]["macro_ap"] for s in range(3)]) for f in fracs]
rmax = [np.max([s1[f"rand_s{s}_{f}"]["macro_ap"] for s in range(3)]) for f in fracs]
ax.errorbar(fracs, rmean, yerr=[np.array(rmean) - np.array(rmin),
                                 np.array(rmax) - np.array(rmean)],
            fmt="-o", ms=4.5, lw=1.4, capsize=3, color=C_S,
            label="Random subsets (3 seeds)")
ax.plot(prevs, pvals, "-s", ms=4, lw=1.3, color=C_ACCENT,
        label="Prevalence ranked")
ax.set_xlabel("Node fraction (%)"); ax.set_ylim(0.4, 0.85)
ax.set_ylabel("Macro average precision")
ax.legend(frameon=False, fontsize=7.6, loc="lower right")
ax.set_title("c  Random vs prevalence selection", fontsize=9.5, loc="left",
             fontweight="bold")
clean(ax)

fig.tight_layout()
out = FIG / "fig_s1_scaling.png"
fig.savefig(out, dpi=200, bbox_inches="tight"); plt.close(fig)
print("saved", out)

# ---------------------------------------------------------------- Fig 4: S5
s5sel = json.loads((BASE / "data/05_results/wp23_selection/s5_selection.json").read_text())
s5r = json.loads((BASE / "data/05_results/wp23_selection/s5_random_uncertainty.json").read_text())
res = s5sel["results"]; cov = s5sel["greedy_node_coverage"]; N = 22319
fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.2))

# (a) performance and coverage vs budget
ax = axes[0]
ks = [5, 10, 20, 40, 80, 150, 250, 308]
ap = [res[f"greedy_k{k}"]["macro_ap"] for k in ks]
ax.plot(ks, ap, "-o", ms=4.5, lw=1.5, color=C_P, label="Macro AP (greedy)")
full = res["greedy_k308"]["macro_ap"]
ax.axhline(0.95 * full, ls="--", lw=0.9, color=C_GREY)
ax.axhline(0.99 * full, ls=":", lw=1.0, color=C_ACCENT)
ax.text(300, 0.95 * full + 0.004, "95%", ha="right", fontsize=7.5, color=C_GREY)
ax.text(300, 0.99 * full + 0.004, "99%", ha="right", fontsize=7.5, color=C_ACCENT)
ax2 = ax.twinx()
ax2.plot(np.arange(1, 309), np.array(cov) / N, "-", lw=1.2, color=C_S,
         label="Node coverage")
ax2.set_ylabel("Node coverage fraction", color=C_S)
ax2.tick_params(axis="y", colors=C_S); ax2.set_ylim(0, 1.05)
ax.set_xlabel("Number of construction genomes (budget $k$)")
ax.set_ylabel("Macro average precision"); ax.set_ylim(0.6, 0.85)
ax.set_xlim(0, 315)
lines, labs_ = ax.get_legend_handles_labels()
l2, lb2 = ax2.get_legend_handles_labels()
ax.legend(lines + l2, labs_ + lb2, frameon=False, fontsize=7.8, loc="lower right")
ax.set_title("a  Performance saturates before coverage", fontsize=9.5,
             loc="left", fontweight="bold")
clean(ax)

# (b) distribution of twenty random subsets per budget, greedy overlaid
ax = axes[1]
budgets = ["k10", "k40", "k150"]
data = [[s5r["units"][kk][str(i)] for i in range(20)] for kk in budgets]
bp = ax.boxplot(data, positions=np.arange(3), widths=0.5, patch_artist=True,
                showfliers=True, medianprops=dict(color=C_P, lw=1.1),
                boxprops=dict(facecolor=C_S, alpha=0.35, edgecolor=C_S),
                whiskerprops=dict(color=C_S), capprops=dict(color=C_S),
                flierprops=dict(marker="o", ms=3, markerfacecolor=C_GREY,
                                markeredgecolor=C_GREY, alpha=0.6))
for i, kk in enumerate(budgets):
    g = s5r["summary"][kk]["greedy_macro_ap"]
    ax.scatter(i, g, marker="D", s=42, color=C_ACCENT, zorder=5,
               edgecolor="white", linewidth=0.5,
               label="Greedy" if i == 0 else None)
ax.set_xticks(np.arange(3)); ax.set_xticklabels(["k=10", "k=40", "k=150"])
ax.set_ylim(0.75, 0.80); ax.set_ylabel("Macro average precision")
ax.legend(frameon=False, fontsize=7.8, loc="upper right")
ax.set_title("b  Greedy vs 20 random subsets", fontsize=9.5,
             loc="left", fontweight="bold")
clean(ax)

fig.tight_layout()
out = FIG / "fig_s5_selection.png"
fig.savefig(out, dpi=200, bbox_inches="tight"); plt.close(fig)
print("saved", out)

# ---------------------------------------------------------------- Fig 5: S6b
s6b = json.loads((BASE / "data/05_results/wp24b_inductive/s6b_sa_inductive_cv.json").read_text())
R = s6b["results"]
fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.2),
                         gridspec_kw={"width_ratios": [1, 1.5, 1]})

# (a) three sets overall
ax = axes[0]
sets3 = ["persistent", "persistent_shell", "all"]
l3 = ["Persistent", "Persistent\n+ shell", "All"]
v3 = [R[s]["macro_ap"] for s in sets3]
bars = ax.bar(np.arange(3), v3, 0.62, color=[C_P, C_S, C_ACCENT],
              edgecolor="white", linewidth=0.5)
for b, v in zip(bars, v3):
    ax.text(b.get_x() + b.get_width() / 2, v + 0.015, f"{v:.3f}",
            ha="center", fontsize=8.3)
ax.text(1.5, 0.86, "cloud neutral\nCI crosses zero", ha="center",
        fontsize=7.2, color=C_GREY)
ax.set_xticks(np.arange(3)); ax.set_xticklabels(l3, fontsize=8)
ax.set_ylim(0, 0.95); ax.set_ylabel("Macro average precision")
ax.set_title("a  S. aureus (inductive)", fontsize=9.5, loc="left",
             fontweight="bold")
clean(ax)

# (b) per-drug, persistent vs persistent+shell
ax = axes[1]
drugs = s6b["drugs"]
short = [d.replace("trimethoprim/sulfamethoxazole", "TMP-SMX") for d in drugs]
pp = [R["persistent"]["per_drug"][d]["macro_ap"] for d in drugs]
ps = [R["persistent_shell"]["per_drug"][d]["macro_ap"] for d in drugs]
x = np.arange(len(drugs)); w = 0.38
ax.bar(x - w / 2, pp, w, label="Persistent", color=C_P,
       edgecolor="white", linewidth=0.4)
ax.bar(x + w / 2, ps, w, label="Persistent + shell", color=C_S,
       edgecolor="white", linewidth=0.4)
ax.set_xticks(x); ax.set_xticklabels(short, rotation=40, ha="right",
                                     fontsize=7.2)
ax.set_ylim(0, 1.08); ax.set_ylabel("Average precision")
ax.legend(frameon=False, fontsize=7.8, loc="upper right")
ax.set_title("b  Per-drug performance (eight drugs)", fontsize=9.5,
             loc="left", fontweight="bold")
clean(ax)

# (c) shell gain under matched persistent+shell minus persistent contrasts.
# E. coli uses the canonical P0-10 partition run; K. pneumoniae uses P0-12,
# where PPanGGOLiN is rebuilt from training genomes in every lineage fold.
import csv as _csv

ax = axes[2]
p010 = json.loads((BASE / "data/05_results/wp24_p0_controls/p0_10_shell_cloud_condition/p0_10_summary_gpu.json").read_text())
kp12_path = BASE / "data/05_results/wp24_p0_controls/p0_12_kp_strict/p0_12_kp_strict_metrics.csv"
with kp12_path.open(newline="", encoding="utf-8") as fh:
    kp12_rows = list(_csv.DictReader(fh))
ec_g = p010["S_given_P"]["mean_delta"]
sa_g = R["persistent_shell"]["macro_ap"] - R["persistent"]["macro_ap"]
kp_g = float(np.mean([float(r["delta_ps_minus_p"]) for r in kp12_rows]))
gains = [ec_g, sa_g, kp_g]
bars = ax.bar(np.arange(3), gains, 0.6, color=[C_S, C_ACCENT, C_GREEN],
              edgecolor="white", linewidth=0.5)
for b, v in zip(bars, gains):
    ax.text(b.get_x() + b.get_width() / 2, v + 0.01, f"+{v:.3f}",
            ha="center", fontsize=8.2)
ax.set_xticks(np.arange(3))
ax.set_xticklabels(["E. coli", "S. aureus", "K. pneumoniae"], fontsize=8)
ax.set_ylim(0, 0.34); ax.set_ylabel("Persistent + shell − persistent AP")
ax.set_title("c  Shell gain under grouped folds", fontsize=9.5,
             loc="left", fontweight="bold")
ax.text(0.0, -0.24,
        "Same PS-minus-P contrast; KP references rebuilt per fold (P0-12).",
        transform=ax.transAxes, fontsize=6.8, ha="left", va="top",
        color="#555555")
clean(ax)

fig.tight_layout()
out = FIG / "fig_s6_species.png"
fig.savefig(out, dpi=200, bbox_inches="tight"); plt.close(fig)
print("saved", out)
