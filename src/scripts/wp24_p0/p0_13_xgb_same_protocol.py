#!/usr/bin/env python3
"""P0-13: same-sample, same-label, same-fold nonlinear baseline.

This runner does not pool published metrics from different papers.  It fits an
XGBoost histogram tree ensemble on exactly the P0-7 canonical endpoint samples
and lineage-grouped folds, using the same binary graph/linear feature matrices
and average-precision metric as the PanPath logistic probes.

The hyperparameters are fixed before fitting and are not selected from test
folds.  Per drug x representation OOF predictions are checkpointed as NPZ;
aggregation can be rerun independently.  This is a gradient-boosted-tree
baseline, not a KMA/ARIBA/CARD gene-detection benchmark.
"""
from __future__ import annotations

import argparse
import csv
import json
import platform
import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

import numpy as np
from scipy.sparse import load_npz
from sklearn.metrics import average_precision_score
from xgboost import XGBClassifier

import p0_7_canonical_retrain as p07
from p0_common import CACHE_DIR, P0_ROOT, atomic_json, log

OUT = P0_ROOT / "p0_13_same_protocol_baselines"
PRED_DIR = OUT / "predictions_xgb"
LR_GPU_PRED_DIR = p07.OUT / "predictions_gpu"
OUT.mkdir(parents=True, exist_ok=True)
PRED_DIR.mkdir(parents=True, exist_ok=True)

SEED = 20261227
N_BOOT = 1000
# Fixed, conservative high-dimensional binary-feature parameters.  No nested
# model selection is performed in this control.
DEFAULT_PARAMS = {
    "n_estimators": 300,
    "max_depth": 6,
    "learning_rate": 0.05,
    "subsample": 0.8,
    "colsample_bytree": 0.2,
    "reg_lambda": 1.0,
    "min_child_weight": 2.0,
    "tree_method": "hist",
    "eval_metric": "aucpr",
}


def safe_name(s: str) -> str:
    return p07.safe_name(s)


def fit_xgb_unit(drug: str, rep: str, rows: np.ndarray, y: np.ndarray,
                 fold: np.ndarray, device: str, n_estimators: int) -> dict:
    path = PRED_DIR / f"{safe_name(drug)}__{rep}.npz"
    if path.exists():
        try:
            d = np.load(path, allow_pickle=True)
            if (
                len(d["oof"]) == len(y)
                and int(d["n_estimators"]) == n_estimators
                and "fold" in d.files
                and np.array_equal(d["fold"], fold)
                and "rows" in d.files
                and np.array_equal(d["rows"], rows)
            ):
                return {"status": "skipped", "drug": drug, "rep": rep,
                        "ap": float(d["ap"])}
        except Exception:
            pass

    t0 = time.time()
    cache = "graph_presence.npz" if rep == "graph" else "linear_presence.npz"
    Xall = load_npz(CACHE_DIR / cache).tocsr()
    oof = np.zeros(len(y), dtype=np.float64)
    fold_ids = sorted(np.unique(fold).tolist())

    for fk in fold_ids:
        tr, te = fold != fk, fold == fk
        Xtr, Xte = Xall[rows[tr]], Xall[rows[te]]
        ytr = y[tr]
        n_pos = max(1, int(ytr.sum()))
        n_neg = max(1, int((1 - ytr).sum()))
        clf = XGBClassifier(
            **{**DEFAULT_PARAMS, "n_estimators": n_estimators},
            device=device,
            random_state=SEED + fk,
            n_jobs=2,
            scale_pos_weight=n_neg / n_pos,
            verbosity=0,
        )
        clf.fit(Xtr, ytr)
        oof[te] = clf.predict_proba(Xte)[:, 1]
        del clf, Xtr, Xte

    ap = float(average_precision_score(y, oof))
    elapsed = time.time() - t0
    tmp = path.with_suffix(".tmp.npz")
    np.savez_compressed(
        tmp,
        drug=drug,
        representation=rep,
        rows=rows,
        y=y,
        fold=fold,
        oof=oof,
        ap=ap,
        n_estimators=n_estimators,
        device=device,
        elapsed_sec=elapsed,
        params_json=json.dumps({**DEFAULT_PARAMS, "n_estimators": n_estimators}),
    )
    tmp.replace(path)
    return {"status": "done", "drug": drug, "rep": rep, "ap": ap,
            "elapsed_sec": elapsed}


def paired_bootstrap(y: np.ndarray, score_a: np.ndarray, score_b: np.ndarray,
                     groups: np.ndarray | None, seed: int,
                     n_boot: int = N_BOOT) -> dict:
    rng = np.random.default_rng(seed)
    if groups is None:
        idx1 = np.flatnonzero(y == 1)
        idx0 = np.flatnonzero(y == 0)
        deltas = []
        for _ in range(n_boot):
            idx = np.concatenate([
                rng.choice(idx1, len(idx1), replace=True),
                rng.choice(idx0, len(idx0), replace=True),
            ])
            deltas.append(average_precision_score(y[idx], score_a[idx]) -
                          average_precision_score(y[idx], score_b[idx]))
        method = "within-class isolate bootstrap"
    else:
        uniq = np.unique(groups)
        by = {g: np.flatnonzero(groups == g) for g in uniq}
        deltas = []
        for _ in range(n_boot):
            chosen = rng.choice(uniq, len(uniq), replace=True)
            idx = np.concatenate([by[g] for g in chosen])
            if len(np.unique(y[idx])) < 2:
                continue
            deltas.append(average_precision_score(y[idx], score_a[idx]) -
                          average_precision_score(y[idx], score_b[idx]))
        method = "lineage-group cluster bootstrap"

    arr = np.asarray(deltas, dtype=float)
    return {
        "method": method,
        "n_boot_valid": int(len(arr)),
        "mean_delta": float(arr.mean()),
        "ci95": [float(np.quantile(arr, 0.025)), float(np.quantile(arr, 0.975))],
    }


def load_lr_npz(drug: str, rep: str = "graph"):
    p = LR_GPU_PRED_DIR / f"{safe_name(drug)}__{rep}.npz"
    if not p.exists():
        p = p07.PRED_DIR / f"{safe_name(drug)}__{rep}.npz"
    if not p.exists():
        return None
    return np.load(p, allow_pickle=True)


def apply_lr_folds(endpoints: dict[str, dict]) -> None:
    """Use the exact fold vector saved with the canonical LR OOF predictions.

    Regenerating folds from labels and ST groups can differ across
    scikit-learn versions even when the nominal random seed is identical.
    P0-13 therefore treats the saved P0-7 NPZ arrays as the fold source of
    truth and verifies row order and labels before fitting.
    """
    for drug, e in endpoints.items():
        d = load_lr_npz(drug, "graph")
        if d is None:
            raise FileNotFoundError(f"Missing P0-7 graph NPZ for {drug}")
        if not np.array_equal(d["rows"], e["rows"]):
            raise ValueError(f"P0-7/P0-13 row mismatch for {drug}")
        if not np.array_equal(d["y"].astype(int), e["y"]):
            raise ValueError(f"P0-7/P0-13 label mismatch for {drug}")
        e["fold"] = d["fold"].astype(int)


def load_lr_oof(drug: str, rep: str, expected_y: np.ndarray) -> np.ndarray | None:
    d = load_lr_npz(drug, rep)
    if d is None:
        return None
    y = d["y"].astype(int)
    if len(y) != len(expected_y) or not np.array_equal(y, expected_y):
        raise ValueError(f"label mismatch between P0-7 and P0-13 for {drug}/{rep}")
    return d["oof"].astype(float)


def aggregate(endpoints: dict[str, dict], device: str, n_estimators: int) -> None:
    apply_lr_folds(endpoints)
    rows = []
    details = {}
    macro_terms = {
        "xgb_graph_minus_lr_graph": [],
        "xgb_graph_minus_xgb_linear": [],
        "xgb_graph_minus_lr_linear": [],
    }

    for drug, e in sorted(endpoints.items()):
        gp = PRED_DIR / f"{safe_name(drug)}__graph.npz"
        lp = PRED_DIR / f"{safe_name(drug)}__linear.npz"
        if not (gp.exists() and lp.exists()):
            continue

        dg = np.load(gp, allow_pickle=True)
        dl = np.load(lp, allow_pickle=True)
        y = dg["y"].astype(int)
        if not np.array_equal(y, e["y"]):
            raise ValueError(f"endpoint y mismatch for {drug}")

        xg, xl = dg["oof"].astype(float), dl["oof"].astype(float)
        lr_g = load_lr_oof(drug, "graph", y)
        lr_l = load_lr_oof(drug, "linear", y)
        if lr_g is None or lr_l is None:
            log(f"skip aggregation for {drug}: missing P0-7 LR prediction", "p0_13")
            continue

        ap_xg = average_precision_score(y, xg)
        ap_xl = average_precision_score(y, xl)
        ap_lrg = average_precision_score(y, lr_g)
        ap_lrl = average_precision_score(y, lr_l)

        comparisons = {
            "xgb_graph_minus_lr_graph": (xg, lr_g),
            "xgb_graph_minus_xgb_linear": (xg, xl),
            "xgb_graph_minus_lr_linear": (xg, lr_l),
        }
        boot = {}
        for j, (name, (a, b)) in enumerate(comparisons.items()):
            # Lineage-cluster resampling is the conservative primary interval.
            boot[name] = {
                "st_cluster": paired_bootstrap(
                    y, a, b, e["groups"],
                    SEED + 100000 + len(rows) * 31 + j
                )
            }
            macro_terms[name].append(float(average_precision_score(y, a) -
                                           average_precision_score(y, b)))

        row = {
            "drug": drug,
            "n": len(y),
            "n_R": int(y.sum()),
            "n_S": int((1 - y).sum()),
            "n_st_groups": int(len(np.unique(e["groups"]))),
            "lr_graph_ap": ap_lrg,
            "xgb_graph_ap": ap_xg,
            "xgb_linear_ap": ap_xl,
            "lr_linear_ap": ap_lrl,
            "xgb_graph_minus_lr_graph": ap_xg - ap_lrg,
            "xgb_graph_minus_xgb_linear": ap_xg - ap_xl,
            "xgb_graph_minus_lr_linear": ap_xg - ap_lrl,
            "xgb_graph_vs_lr_graph_st_low": boot["xgb_graph_minus_lr_graph"]["st_cluster"]["ci95"][0],
            "xgb_graph_vs_lr_graph_st_high": boot["xgb_graph_minus_lr_graph"]["st_cluster"]["ci95"][1],
            "xgb_graph_vs_xgb_linear_st_low": boot["xgb_graph_minus_xgb_linear"]["st_cluster"]["ci95"][0],
            "xgb_graph_vs_xgb_linear_st_high": boot["xgb_graph_minus_xgb_linear"]["st_cluster"]["ci95"][1],
        }
        rows.append(row)
        details[drug] = {
            "gids": e["gids"],
            "groups": e["groups"].tolist(),
            "fold": e["fold"].tolist(),
            "bootstrap": boot,
            "xgb_graph_elapsed_sec": float(dg["elapsed_sec"]),
            "xgb_linear_elapsed_sec": float(dl["elapsed_sec"]),
        }

    if not rows:
        return

    csv_path = OUT / "p0_13_same_protocol_metrics.csv"
    tmp = csv_path.with_suffix(".csv.tmp")
    with tmp.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    tmp.replace(csv_path)

    rng = np.random.default_rng(SEED + 999)
    macro = {}
    for name, vals in macro_terms.items():
        arr = np.asarray(vals)
        boot_means = []
        for _ in range(N_BOOT):
            boot_means.append(rng.choice(arr, len(arr), replace=True).mean())
        macro[name] = {
            "mean": float(arr.mean()),
            "drug_bootstrap_ci95": [float(np.quantile(boot_means, 0.025)),
                                    float(np.quantile(boot_means, 0.975))],
            "n_positive": int((arr > 0).sum()),
            "n_endpoints": int(len(arr)),
        }

    summary = {
        "status": "done",
        "n_endpoints": len(rows),
        "macro_ap": {
            "lr_graph": float(np.mean([r["lr_graph_ap"] for r in rows])),
            "xgb_graph": float(np.mean([r["xgb_graph_ap"] for r in rows])),
            "xgb_linear": float(np.mean([r["xgb_linear_ap"] for r in rows])),
            "lr_linear": float(np.mean([r["lr_linear_ap"] for r in rows])),
        },
        "macro_paired_deltas": macro,
        "protocol": {
            "labels": "P0-7 canonical strict merged endpoints",
            "folds": "same five lineage-grouped StratifiedGroupKFold folds as P0-7",
            "features": "same binary graph_presence and linear_presence matrices",
            "metric": "average precision; pooled out-of-fold predictions",
            "hyperparameter_selection": "fixed a priori; no test-fold tuning",
            "limitation": "XGBoost tree-ensemble baseline only; not KMA/ARIBA/CARD or literature pooling",
        },
        "xgb": {
            "version": __import__("xgboost").__version__,
            "device_requested": device,
            "n_estimators": n_estimators,
            "params": {**DEFAULT_PARAMS, "n_estimators": n_estimators},
        },
        "python": platform.python_version(),
        "seed": SEED,
        "n_boot": N_BOOT,
    }
    atomic_json(OUT / "p0_13_same_protocol_summary.json", summary)
    atomic_json(OUT / "p0_13_details.json", details)
    log(f"P0-13 aggregate done: {len(rows)} endpoints; {macro}", "p0_13")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--aggregate-only", action="store_true")
    ap.add_argument("--device", default="cuda")
    ap.add_argument("--n-estimators", type=int, default=DEFAULT_PARAMS["n_estimators"])
    args = ap.parse_args()

    gids = json.loads((CACHE_DIR / "gids.json").read_text(encoding="utf-8"))
    gid_row = {g: i for i, g in enumerate(gids)}
    endpoints = p07.load_endpoints(gid_row)
    apply_lr_folds(endpoints)
    atomic_json(OUT / "endpoint_design.json", {
        "n_endpoints": len(endpoints),
        "endpoints": {d: {"n": len(e["y"]), "n_R": int(e["y"].sum())}
                      for d, e in endpoints.items()},
    })

    if not args.aggregate_only:
        total = len(endpoints) * 2
        done = 0
        t_start = time.time()
        for drug, e in sorted(endpoints.items()):
            for rep in ("graph", "linear"):
                res = fit_xgb_unit(drug, rep, e["rows"], e["y"], e["fold"],
                                   args.device, args.n_estimators)
                done += 1
                atomic_json(OUT / "progress.json", {
                    "status": "running", "done": done, "total": total,
                    "last_drug": drug, "last_representation": rep,
                    "last_ap": res.get("ap"), "elapsed_sec": time.time() - t_start,
                })
                if done % 6 == 0 or done == total:
                    log(f"P0-13 {done}/{total} {drug} {rep} AP={res.get('ap'):.6f}", "p0_13")
        atomic_json(OUT / "fit_complete.json", {
            "status": "done", "units": total, "elapsed_sec": time.time() - t_start,
        })

    aggregate(endpoints, args.device, args.n_estimators)


if __name__ == "__main__":
    main()
