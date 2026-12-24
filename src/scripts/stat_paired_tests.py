#!/usr/bin/env python3
"""WP10 #1: paired significance tests for graph vs linear grouped CV.

For each metric (AUROC, AUPRC, F1) across the 33 antibiotics:
- paired Wilcoxon signed-rank test
- rank-biserial effect size (matched-pairs)
- mean / median paired difference
- Cohen's d_z (mean diff / SD of diffs)
- bootstrap 95% CI of the mean difference
Also writes per-antibiotic paired differences.
"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = _ROOT
SRC = ROOT / "data/05_results/wp4_full/full_grouped_cv.csv"
OUTDIR = ROOT / "data/05_results/wp10_extension"
OUTDIR.mkdir(parents=True, exist_ok=True)

METRICS = ["auroc", "auprc", "f1"]
RNG = np.random.default_rng(20261219)
N_BOOT = 10000


def bootstrap_mean_ci(diffs, n_boot=N_BOOT, alpha=0.05):
    n = len(diffs)
    idx = RNG.integers(0, n, size=(n_boot, n))
    means = diffs[idx].mean(axis=1)
    lo, hi = np.quantile(means, [alpha / 2, 1 - alpha / 2])
    return float(lo), float(hi)


def main():
    df = pd.read_csv(SRC)
    pivot = df.pivot(index="antibiotic", columns="view", values=METRICS)

    detail_rows = []
    summary = {}
    for metric in METRICS:
        g = pivot[metric]["graph"].to_numpy(dtype=float)
        l = pivot[metric]["linear"].to_numpy(dtype=float)
        ab = pivot[metric]["graph"].index.to_numpy()
        diffs = g - l
        n = len(diffs)

        # per-antibiotic detail
        for a, gv, lv, d in zip(ab, g, l, diffs):
            detail_rows.append({
                "metric": metric, "antibiotic": a,
                "graph": gv, "linear": lv, "diff": d,
            })

        # Wilcoxon (two-sided). wilcoxon statistic W is sum of positive ranks
        # under scipy's default convention.
        nonzero = diffs[diffs != 0]
        if len(nonzero) >= 1:
            w_stat, p_val = stats.wilcoxon(g, l, alternative="two-sided")
        else:
            w_stat, p_val = np.nan, 1.0

        # rank-biserial correlation: r = 1 - 2W / (n(n+1)/2)
        # with W the sum of ranks of the smaller/positive group per scipy.
        rank_sum_pos = stats.wilcoxon(diffs, alternative="two-sided",
                                      method="approx").statistic
        total_ranks = n * (n + 1) / 2.0
        rank_biserial = 1.0 - 2.0 * rank_sum_pos / total_ranks

        mean_d = float(np.mean(diffs))
        median_d = float(np.median(diffs))
        sd_d = float(np.std(diffs, ddof=1))
        cohen_dz = mean_d / sd_d if sd_d > 0 else np.nan
        ci_lo, ci_hi = bootstrap_mean_ci(diffs)

        # one-sided p: graph > linear (directional claim)
        _, p_one = stats.wilcoxon(g, l, alternative="greater")

        summary[metric] = {
            "n_antibiotics": int(n),
            "n_graph_wins": int(np.sum(diffs > 0)),
            "n_ties": int(np.sum(diffs == 0)),
            "wilcoxon_W": float(w_stat),
            "p_two_sided": float(p_val),
            "p_one_sided_greater": float(p_one),
            "rank_biserial_r": float(rank_biserial),
            "mean_diff": mean_d,
            "median_diff": median_d,
            "sd_diff": sd_d,
            "cohen_dz": float(cohen_dz),
            "bootstrap_ci95_mean_diff": [ci_lo, ci_hi],
            "min_diff": float(np.min(diffs)),
            "max_diff": float(np.max(diffs)),
        }

    pd.DataFrame(detail_rows).to_csv(
        OUTDIR / "paired_diffs_detail.csv", index=False)
    with open(OUTDIR / "paired_tests_summary.json", "w") as fh:
        json.dump(summary, fh, indent=2)

    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
