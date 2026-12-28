#!/usr/bin/env python3
"""MEM case-control expansion for P0-4.

The original depth-matched Liverpool subset contained no meropenem-resistant
isolate, making AP undefined.  This script evaluates all available MEM R/S
isolates with exact 300,000-pair re-anchored evidence and reports:

* empirical enriched-cohort metrics;
* class-balanced weighted metrics;
* metrics reweighted to the full strict Liverpool MEM prevalence;
* stratified isolate bootstrap intervals for graph vs linear AP differences.

It never assigns AP=0 when a class is absent; such a run is marked NE.
"""
from __future__ import annotations

import argparse
import json
import time

import numpy as np
from scipy.sparse import csr_matrix
from sklearn.metrics import (
    average_precision_score,
    balanced_accuracy_score,
    roc_auc_score,
)

from p0_common import CACHE_DIR, P0_ROOT, atomic_json, log, save_csv
import p0_4_count_depth as count_mod
import p0_4_raw_predict as raw_mod

OUT = P0_ROOT / "p0_4_real_depth"
PRED_DIR = OUT / "mem_expand_predictions"
PRED_DIR.mkdir(parents=True, exist_ok=True)
DRUG = "meropenem"
N_BOOT = 2000
SEED = 20261227


def weights_for(y: np.ndarray, prevalence: float | None) -> np.ndarray | None:
    n1 = int(np.sum(y == 1))
    n0 = int(np.sum(y == 0))
    if prevalence is None:
        # Equal effective class mass, independent of the sampled R:S ratio.
        return np.where(y == 1, 0.5 / max(n1, 1), 0.5 / max(n0, 1))
    pi = float(prevalence)
    return np.where(y == 1, pi / max(n1, 1), (1.0 - pi) / max(n0, 1))


def metric_bundle_weighted(y: np.ndarray, p: np.ndarray,
                           w: np.ndarray | None) -> dict:
    pred = (p >= 0.5).astype(int)
    out = {
        "n": int(len(y)),
        "n_R": int(y.sum()),
        "n_S": int((y == 0).sum()),
        "auprc": float(average_precision_score(y, p, sample_weight=w)),
        "auroc": float(roc_auc_score(y, p, sample_weight=w)),
        "balanced_accuracy": float(
            balanced_accuracy_score(y, pred, sample_weight=w)
        ),
    }
    # Weighted confusion counts are effective sample masses, not raw isolates.
    for name, mask in [
        ("tp", (y == 1) & (pred == 1)),
        ("fn", (y == 1) & (pred == 0)),
        ("tn", (y == 0) & (pred == 0)),
        ("fp", (y == 0) & (pred == 1)),
    ]:
        out[name + "_weighted"] = float(w[mask].sum()) if w is not None else int(mask.sum())
    tp, fn = out["tp_weighted"], out["fn_weighted"]
    tn, fp = out["tn_weighted"], out["fp_weighted"]
    out["sensitivity"] = float(tp / max(tp + fn, 1e-12))
    out["specificity"] = float(tn / max(tn + fp, 1e-12))
    return out


def stratified_bootstrap(y, pg, pl, target_pi: float) -> dict:
    rng = np.random.default_rng(SEED)
    pos = np.flatnonzero(y == 1)
    neg = np.flatnonzero(y == 0)
    n1, n0 = len(pos), len(neg)
    schemes = {"empirical": None, "balanced": 0.5, "target_prevalence": target_pi}
    records = {name: {"g": [], "l": [], "delta": []} for name in schemes}

    for _ in range(N_BOOT):
        bi = np.concatenate([
            rng.choice(pos, n1, replace=True),
            rng.choice(neg, n0, replace=True),
        ])
        yb = y[bi]
        if len(np.unique(yb)) < 2:
            continue
        for name, pi in schemes.items():
            w = None if pi is None else weights_for(yb, pi)
            ag = average_precision_score(yb, pg[bi], sample_weight=w)
            al = average_precision_score(yb, pl[bi], sample_weight=w)
            records[name]["g"].append(ag)
            records[name]["l"].append(al)
            records[name]["delta"].append(ag - al)

    ci = {}
    for name, vals in records.items():
        ci[name] = {
            "graph_auprc_ci95": [float(np.quantile(vals["g"], 0.025)),
                                 float(np.quantile(vals["g"], 0.975))],
            "linear_auprc_ci95": [float(np.quantile(vals["l"], 0.025)),
                                  float(np.quantile(vals["l"], 0.975))],
            "graph_minus_linear_ci95": [
                float(np.quantile(vals["delta"], 0.025)),
                float(np.quantile(vals["delta"], 0.975)),
            ],
            "graph_minus_linear_mean": float(np.mean(vals["delta"])),
            "valid_bootstraps": len(vals["delta"]),
        }
    return ci


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--isolate-file", type=str,
                    default=str(OUT / "mem_expand_isolates.txt"))
    ap.add_argument("--expected-r", type=int, default=120)
    ap.add_argument("--expected-s", type=int, default=547)
    ap.add_argument("--output-tag", default="mem_expand",
                    help="Output stem tag; use mem667 for the repaired 667-isolate increment.")
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    expected = args.expected_r + args.expected_s
    tag = "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in args.output_tag)
    summary_path = OUT / f"p0_4_{tag}_summary.json"
    bootstrap_path = OUT / f"p0_4_{tag}_bootstrap.json"
    csv_path = OUT / f"p0_4_{tag}_drug_summary.csv"
    pred_path = PRED_DIR / f"{tag}.npz"
    all_ids = [
        x.strip() for x in open(args.isolate_file, encoding="utf-8")
        if x.strip() and not x.startswith("#")
    ]
    labels = count_mod.load_labels(all_ids)
    if DRUG not in labels:
        raise RuntimeError("No MEM labels found")
    y_all, ids_all = labels[DRUG]

    g, l, available, raw_meta = raw_mod.load_raw_arrays(ids_all)
    keep = available
    ids = [x for x, ok in zip(ids_all, keep) if ok]
    y = y_all[keep]
    log(f"MEM available depth evidence: {len(ids)}; R={int(y.sum())}, "
        f"S={int((y == 0).sum())}", "p0_4_mem_expand")

    if len(np.unique(y)) < 2:
        result = {
            "status": "not_estimable",
            "reason": "only one class has valid 300k evidence",
            "n": int(len(y)), "n_R": int(y.sum()), "n_S": int((y == 0).sum()),
            "expected_total": expected,
        }
        atomic_json(summary_path, result)
        print(json.dumps(result, indent=2))
        return

    gids = json.loads((CACHE_DIR / "gids.json").read_text(encoding="utf-8"))
    models = count_mod.fit_internal_models(gids, [DRUG])
    iso_pos = {x: i for i, x in enumerate(ids_all)}
    idx = np.array([iso_pos[x] for x in ids], dtype=int)

    Xg = csr_matrix((g[idx] > 0).astype(np.uint8))
    Xl = csr_matrix((l[idx] > 0).astype(np.uint8))
    pg = models[(DRUG, "graph")].predict_proba(Xg)[:, 1]
    pl = models[(DRUG, "linear")].predict_proba(Xl)[:, 1]

    target_pi = args.expected_r / expected
    weights = {
        "empirical": None,
        "balanced": weights_for(y, 0.5),
        "target_prevalence": weights_for(y, target_pi),
    }
    metrics = {}
    for name, w in weights.items():
        metrics[name] = {
            "graph": metric_bundle_weighted(y, pg, w),
            "linear": metric_bundle_weighted(y, pl, w),
        }
        metrics[name]["graph_minus_linear_auprc"] = (
            metrics[name]["graph"]["auprc"] - metrics[name]["linear"]["auprc"]
        )

    ci = stratified_bootstrap(y, pg, pl, target_pi)
    complete = (
        int(y.sum()) == args.expected_r
        and int((y == 0).sum()) == args.expected_s
    )
    result = {
        "status": "complete" if complete else "partial_available_evidence",
        "drug": DRUG,
        "n": len(ids),
        "n_R": int(y.sum()),
        "n_S": int((y == 0).sum()),
        "expected_R": args.expected_r,
        "expected_S": args.expected_s,
        "target_cohort_prevalence": target_pi,
        "weighting_note": (
            "empirical is enriched case-control AP; balanced gives equal class "
            "mass; target_prevalence reweights score distributions to the "
            "full strict Liverpool MEM R fraction."
        ),
        "metrics": metrics,
        "bootstrap": ci,
        "generated_at": time.strftime("%Y-%m-%d %H:%M:%S"),
    }

    result["output_tag"] = tag
    atomic_json(summary_path, result)
    atomic_json(bootstrap_path, ci)
    save_csv(
        csv_path,
        ["drug", "weighting", "n", "n_R", "n_S", "graph_auprc", "linear_auprc",
         "delta_auprc", "graph_auroc", "linear_auroc", "graph_bacc",
         "linear_bacc", "graph_sensitivity", "graph_specificity"],
        [{
            "drug": DRUG,
            "weighting": wname,
            "n": m["graph"]["n"],
            "n_R": m["graph"]["n_R"],
            "n_S": m["graph"]["n_S"],
            "graph_auprc": m["graph"]["auprc"],
            "linear_auprc": m["linear"]["auprc"],
            "delta_auprc": m["graph_minus_linear_auprc"],
            "graph_auroc": m["graph"]["auroc"],
            "linear_auroc": m["linear"]["auroc"],
            "graph_bacc": m["graph"]["balanced_accuracy"],
            "linear_bacc": m["linear"]["balanced_accuracy"],
            "graph_sensitivity": m["graph"]["sensitivity"],
            "graph_specificity": m["graph"]["specificity"],
        } for wname, m in metrics.items()],
    )

    np.savez_compressed(
        pred_path,
        isolate=np.asarray(ids), y=y, prob_graph=pg, prob_linear=pl,
        target_prevalence=target_pi,
        metrics_json=json.dumps(metrics), bootstrap_json=json.dumps(ci),
    )
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
