#!/usr/bin/env python3
"""Build R10 primary-analysis tables and figure from P0-7 canonical OOF files.

The canonical strict-label refit is the R10 primary benchmark.  This script does
not refit models: it audits saved fold/row alignment and derives display metrics
(AP, AUROC, fixed-threshold F1/balanced accuracy) from pooled out-of-fold scores.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.metrics import (
    average_precision_score,
    balanced_accuracy_score,
    f1_score,
    roc_auc_score,
)

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from p0_common import P0_ROOT, atomic_json  # noqa: E402

P07 = P0_ROOT / "p0_7_canonical_retrain"
LR_DIR = P07 / "predictions_gpu"
XGB_DIR = P0_ROOT / "p0_13_same_protocol_baselines" / "predictions_xgb"
OUT = P0_ROOT / "r10_primary_canonical"
FIG_DIR = P0_ROOT.parents[1] / "05_results" / "figures"
OUT.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

SEED = 20261228
N_BOOT = 10000


def safe_name(s: str) -> str:
    return "".join(ch if ch.isalnum() or ch in "._-=" else "_" for ch in str(s))


def fold_permutation_match(a: np.ndarray, b: np.ndarray) -> tuple[bool, int]:
    """Return exact equality and number of row mismatches under best fold relabeling."""
    exact = bool(np.array_equal(a, b))
    best_mismatch = len(a)
    a_levels = sorted(np.unique(a).tolist())
    b_levels = sorted(np.unique(b).tolist())
    if len(a_levels) == len(b_levels):
        # Five folds: enumerate all bijections.
        import itertools
        for perm in itertools.permutations(b_levels):
            mapping = {old: new for old, new in zip(b_levels, perm)}
            mapped = np.array([mapping[v] for v in b], dtype=a.dtype)
            best_mismatch = min(best_mismatch, int(np.sum(a != mapped)))
    return exact, best_mismatch


def load_npz(path: Path) -> dict:
    if not path.exists():
        raise FileNotFoundError(path)
    return dict(np.load(path, allow_pickle=True))


def main() -> None:
    metrics_csv = P07 / "p0_7_gpu_metrics.csv"
    with metrics_csv.open(encoding="utf-8") as fh:
        metric_rows = list(csv.DictReader(fh))

    rows = []
    audit = {
        "lr_graph_vs_linear": [],
        "lr_vs_xgb": [],
        "xgb_graph_vs_linear": [],
        "all_exact": True,
    }
    total_n = 0
    deltas = []

    for m in metric_rows:
        drug = m["drug"]
        stem = safe_name(drug)
        lg = load_npz(LR_DIR / f"{stem}__graph.npz")
        ll = load_npz(LR_DIR / f"{stem}__linear.npz")
        y = lg["y"].astype(int)
        pg = lg["oof"].astype(float)
        pl = ll["oof"].astype(float)

        if not np.array_equal(y, ll["y"].astype(int)):
            raise ValueError(f"label mismatch graph/linear: {drug}")
        if not np.array_equal(lg["rows"], ll["rows"]):
            raise ValueError(f"row mismatch graph/linear: {drug}")

        exact_gl, mismatch_gl = fold_permutation_match(lg["fold"], ll["fold"])
        audit["lr_graph_vs_linear"].append({
            "drug": drug, "exact": exact_gl, "best_relabel_mismatches": mismatch_gl
        })
        audit["all_exact"] &= exact_gl and mismatch_gl == 0

        xg_path = XGB_DIR / f"{stem}__graph.npz"
        xl_path = XGB_DIR / f"{stem}__linear.npz"
        if xg_path.exists() and xl_path.exists():
            xg = load_npz(xg_path)
            xl = load_npz(xl_path)
            for name, xd, ld in [("graph", xg, lg), ("linear", xl, ll)]:
                if not np.array_equal(y, xd["y"].astype(int)):
                    raise ValueError(f"XGB label mismatch {drug}/{name}")
                if not np.array_equal(ld["rows"], xd["rows"]):
                    raise ValueError(f"XGB row mismatch {drug}/{name}")
                exact, mismatch = fold_permutation_match(ld["fold"], xd["fold"])
                audit["lr_vs_xgb"].append({
                    "drug": drug, "representation": name,
                    "exact": exact, "best_relabel_mismatches": mismatch,
                })
                audit["all_exact"] &= exact and mismatch == 0

            exact_xx, mismatch_xx = fold_permutation_match(xg["fold"], xl["fold"])
            audit["xgb_graph_vs_linear"].append({
                "drug": drug, "exact": exact_xx,
                "best_relabel_mismatches": mismatch_xx,
            })
            audit["all_exact"] &= exact_xx and mismatch_xx == 0

        pred_g = (pg >= 0.5).astype(int)
        pred_l = (pl >= 0.5).astype(int)
        ap_g = average_precision_score(y, pg)
        ap_l = average_precision_score(y, pl)
        auc_g = roc_auc_score(y, pg)
        auc_l = roc_auc_score(y, pl)
        f1_g = f1_score(y, pred_g, zero_division=0)
        f1_l = f1_score(y, pred_l, zero_division=0)
        ba_g = balanced_accuracy_score(y, pred_g)
        ba_l = balanced_accuracy_score(y, pred_l)
        delta = ap_g - ap_l
        deltas.append(delta)
        total_n += len(y)

        rows.append({
            "drug": drug,
            "n": len(y),
            "n_R": int(y.sum()),
            "n_S": int((1 - y).sum()),
            "n_st_groups": int(m["n_st_groups"]),
            "graph_ap": ap_g,
            "linear_ap": ap_l,
            "delta_ap": delta,
            "graph_auroc": auc_g,
            "linear_auroc": auc_l,
            "graph_f1_at_0.5": f1_g,
            "linear_f1_at_0.5": f1_l,
            "graph_balanced_accuracy_at_0.5": ba_g,
            "linear_balanced_accuracy_at_0.5": ba_l,
            "within_class_boot_low": float(m["stratified_boot_low"]),
            "within_class_boot_high": float(m["stratified_boot_high"]),
            "st_boot_low": float(m["st_boot_low"]),
            "st_boot_high": float(m["st_boot_high"]),
        })

    deltas_arr = np.asarray(deltas, dtype=float)
    rng = np.random.default_rng(SEED)
    boot_means = np.array([
        rng.choice(deltas_arr, len(deltas_arr), replace=True).mean()
        for _ in range(N_BOOT)
    ])

    summary = {
        "status": "done",
        "analysis": "R10 primary canonical strict-label pooled OOF benchmark",
        "n_isolates_note": "Rows are endpoint-isolate pairs; isolate count is 9,412 in P0-7 design.",
        "n_endpoint_pairs": total_n,
        "n_endpoints": len(rows),
        "macro_graph_ap": float(np.mean([r["graph_ap"] for r in rows])),
        "macro_linear_ap": float(np.mean([r["linear_ap"] for r in rows])),
        "macro_delta_ap": float(deltas_arr.mean()),
        "endpoint_bootstrap_ci95": [
            float(np.percentile(boot_means, 2.5)),
            float(np.percentile(boot_means, 97.5)),
        ],
        "n_positive": int(np.sum(deltas_arr > 0)),
        "macro_graph_auroc": float(np.mean([r["graph_auroc"] for r in rows])),
        "macro_linear_auroc": float(np.mean([r["linear_auroc"] for r in rows])),
        "macro_graph_f1_at_0.5": float(np.mean([r["graph_f1_at_0.5"] for r in rows])),
        "macro_linear_f1_at_0.5": float(np.mean([r["linear_f1_at_0.5"] for r in rows])),
        "macro_graph_balanced_accuracy_at_0.5": float(np.mean([r["graph_balanced_accuracy_at_0.5"] for r in rows])),
        "macro_linear_balanced_accuracy_at_0.5": float(np.mean([r["linear_balanced_accuracy_at_0.5"] for r in rows])),
        "threshold_note": "F1 and balanced accuracy use pooled OOF scores thresholded at 0.5; class weights were balanced in training and this is not prevalence calibration.",
        "fold_audit": {
            "all_exact": audit["all_exact"],
            "n_lr_graph_linear": len(audit["lr_graph_vs_linear"]),
            "n_lr_xgb_comparisons": len(audit["lr_vs_xgb"]),
            "max_best_relabel_mismatches": max(
                [x["best_relabel_mismatches"] for x in audit["lr_graph_vs_linear"]]
                + [x["best_relabel_mismatches"] for x in audit["lr_vs_xgb"]]
                + [x["best_relabel_mismatches"] for x in audit["xgb_graph_vs_linear"]]
            ),
        },
        "seeds": {"fold": 20261218, "p07_bootstrap": 20261227, "r10_endpoint_bootstrap": SEED},
    }

    fields = list(rows[0].keys())
    csv_path = OUT / "r10_canonical_primary_metrics.csv"
    tmp_csv = csv_path.with_suffix(".csv.tmp")
    with tmp_csv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    tmp_csv.replace(csv_path)

    atomic_json(OUT / "r10_canonical_primary_summary.json", summary)
    atomic_json(OUT / "r10_fold_alignment_audit.json", audit)

    # Figure 2 replacement: canonical per-endpoint AP scatter.
    fig, ax = plt.subplots(figsize=(5.2, 4.8), dpi=300)
    x = np.array([r["linear_ap"] for r in rows])
    y = np.array([r["graph_ap"] for r in rows])
    ax.scatter(x, y, s=24, color="#2C7FB8", edgecolor="white", linewidth=0.5, alpha=0.88)
    lo = min(x.min(), y.min()) - 0.03
    hi = max(x.max(), y.max()) + 0.03
    ax.plot([lo, hi], [lo, hi], color="#555555", lw=1.0, ls="--")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_xlabel("MG1655 single-reference AP")
    ax.set_ylabel("Species-wide family library AP")
    ax.set_title("Canonical endpoints (n=33)")
    ax.spines[["top", "right"]].set_visible(False)
    ax.text(
        0.04, 0.96,
        f"Macro AP {summary['macro_linear_ap']:.3f} → {summary['macro_graph_ap']:.3f}\n"
        f"Δ = +{summary['macro_delta_ap']:.3f}",
        transform=ax.transAxes, va="top", ha="left", fontsize=9,
        bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#CCCCCC", alpha=0.9),
    )
    fig.tight_layout()
    fig_path = FIG_DIR / "fig2_canonical_r10.png"
    fig.savefig(fig_path, bbox_inches="tight")
    fig.savefig(OUT / "fig2_canonical_r10.png", bbox_inches="tight")
    plt.close(fig)

    print(json.dumps({**summary, "figure": str(fig_path), "csv": str(csv_path)}, indent=2))


if __name__ == "__main__":
    main()
