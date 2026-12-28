#!/usr/bin/env python3
"""P0-4a: depth-matched external panel evaluation.

This script reuses the 300,000-pair Liverpool evidence NPZ files and evaluates
all frozen P0-4 antibiotics with enough R/S isolates.  It deliberately keeps
three inference layers separate:

1. ranking metrics (AP/AUROC), including class-balanced and MEM target-prior
   weighting;
2. deployment-threshold metrics at the default 0.5 threshold and at a
   sensitivity target locked using *internal* out-of-fold predictions;
3. uncertainty from class-stratified isolate bootstrap and, when an ST map is
   supplied, whole-cluster bootstrap.

The Liverpool panel was sampled through MEM R/S status.  Non-MEM prevalence and
macro metrics are therefore secondary MEM-enriched-panel results, not natural
prevalence estimates for those antibiotics.
"""
from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix, load_npz
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    average_precision_score,
    brier_score_loss,
    roc_auc_score,
)

from p0_common import CACHE_DIR, OOF_DIR, P0_ROOT, atomic_json, log, save_csv
import p0_4_count_depth as count_mod
import p0_4_raw_predict as raw_mod

OUT = P0_ROOT / "p0_4_external_panel"
PRED_DIR = OUT / "external_predictions"
CV_DIR = OUT / "cv_fold_predictions"
for d in (OUT, PRED_DIR, CV_DIR):
    d.mkdir(parents=True, exist_ok=True)

SEED = 20261227
N_BOOT = 2000
TARGET_SENSITIVITY = 0.80
MIN_TOTAL = 40
MIN_CLASS = 10

DRUG_TITLE = {
    "amoxicillin/clavulanic acid": "Amoxicillin-clavulanate",
    "ampicillin": "Ampicillin",
    "cefoxitin": "Cefoxitin",
    "ciprofloxacin": "Ciprofloxacin",
    "ertapenem": "Ertapenem",
    "gentamicin": "Gentamicin",
    "meropenem": "Meropenem",
    "piperacillin/tazobactam": "Piperacillin-tazobactam",
}


def safe_name(drug: str) -> str:
    return drug.replace("/", "__").replace(" ", "_")


def ap_with_optional_weights(y: np.ndarray, p: np.ndarray,
                             weights: np.ndarray | None) -> float:
    if len(np.unique(y)) < 2:
        return float("nan")
    return float(average_precision_score(y, p, sample_weight=weights))


def class_weights(y: np.ndarray, prevalence: float | None = None) -> np.ndarray:
    n1 = int(np.sum(y == 1))
    n0 = int(np.sum(y == 0))
    if prevalence is None:
        return np.where(y == 1, 0.5 / max(n1, 1), 0.5 / max(n0, 1))
    pi = float(prevalence)
    return np.where(
        y == 1,
        pi / max(n1, 1),
        (1.0 - pi) / max(n0, 1),
    )


def threshold_at_sensitivity(y: np.ndarray, p: np.ndarray,
                             target: float = TARGET_SENSITIVITY) -> tuple[float, float]:
    """Largest positive-score cutoff whose empirical sensitivity is >= target."""
    pos = p[y == 1]
    if len(pos) == 0:
        return float("nan"), float("nan")
    q = float(np.quantile(pos, 1.0 - target, method="lower"))
    sens = float(np.mean(p[y == 1] >= q))
    return q, sens


def confusion_metrics(y: np.ndarray, pred: np.ndarray) -> dict:
    tp = int(np.sum((y == 1) & (pred == 1)))
    fn = int(np.sum((y == 1) & (pred == 0)))
    tn = int(np.sum((y == 0) & (pred == 0)))
    fp = int(np.sum((y == 0) & (pred == 1)))
    sens = tp / max(tp + fn, 1)
    spec = tn / max(tn + fp, 1)
    ppv = tp / max(tp + fp, 1)
    npv = tn / max(tn + fn, 1)
    return {
        "tp": tp, "fn": fn, "tn": tn, "fp": fp,
        "sensitivity": float(sens),
        "specificity": float(spec),
        "ppv": float(ppv),
        "npv": float(npv),
        "balanced_accuracy": float((sens + spec) / 2.0),
    }


def evaluate_thresholds(y: np.ndarray, p: np.ndarray, thresholds: dict[str, float]) -> dict:
    out = {}
    for name, thr in thresholds.items():
        if not np.isfinite(thr):
            continue
        pred = (p >= thr).astype(int)
        out[name] = {"threshold": float(thr), **confusion_metrics(y, pred)}
    return out


def fit_platt(oof_p: np.ndarray, y: np.ndarray) -> LogisticRegression:
    cal = LogisticRegression(C=1e6, solver="lbfgs", max_iter=2000)
    cal.fit(oof_p.reshape(-1, 1), y)
    return cal


def load_st_map(path: str | None) -> dict[str, str]:
    if not path:
        return {}
    p = Path(path)
    if not p.exists():
        log(f"ST map not found: {p}", "p0_4a")
        return {}
    df = pd.read_csv(p)
    cols = {c.lower(): c for c in df.columns}
    iso_col = cols.get("isolate") or cols.get("genome_id") or cols.get("id")
    st_col = cols.get("st") or cols.get("sequence_type") or cols.get("mlst")
    if not iso_col or not st_col:
        raise ValueError("ST map must contain isolate/genome_id and ST columns")
    out = {}
    for row in df.itertuples(index=False):
        iso = str(getattr(row, iso_col))
        st = str(getattr(row, st_col)).strip()
        if st and st.lower() not in {"nan", "none", "na", ""}:
            out[iso] = st
    return out


def isolate_bootstrap(y: np.ndarray, pg: np.ndarray, pl: np.ndarray,
                      thresholds_g: dict, thresholds_l: dict,
                      target_pi: float | None, n_boot: int,
                      pg_cal: np.ndarray | None = None,
                      pl_cal: np.ndarray | None = None) -> dict:
    rng = np.random.default_rng(SEED)
    pos = np.flatnonzero(y == 1)
    neg = np.flatnonzero(y == 0)
    records = {
        "delta_ap": [], "graph_ap": [], "linear_ap": [],
        "balanced_delta_ap": [], "target_delta_ap": [],
        "locked_sens_g": [], "locked_sens_l": [],
        "cal_sens_g": [], "cal_sens_l": [],
    }
    for _ in range(n_boot):
        bi = np.concatenate([
            rng.choice(pos, len(pos), replace=True),
            rng.choice(neg, len(neg), replace=True),
        ])
        yb, yg, yl = y[bi], pg[bi], pl[bi]
        if len(np.unique(yb)) < 2:
            continue
        records["graph_ap"].append(average_precision_score(yb, yg))
        records["linear_ap"].append(average_precision_score(yb, yl))
        records["delta_ap"].append(records["graph_ap"][-1] - records["linear_ap"][-1])

        wb = class_weights(yb, None)
        agb = average_precision_score(yb, yg, sample_weight=wb)
        alb = average_precision_score(yb, yl, sample_weight=wb)
        records["balanced_delta_ap"].append(agb - alb)

        if target_pi is not None:
            wt = class_weights(yb, target_pi)
            agt = average_precision_score(yb, yg, sample_weight=wt)
            alt = average_precision_score(yb, yl, sample_weight=wt)
            records["target_delta_ap"].append(agt - alt)

        n_pos = max(int(np.sum(yb == 1)), 1)
        threshold_specs = [
            ("locked_oof_sens80", "locked_sens", yg, yl),
            ("calibrated_oof_sens80", "cal_sens", pg_cal, pl_cal),
        ]
        for key, store, score_g_all, score_l_all in threshold_specs:
            if score_g_all is not None and key in thresholds_g:
                pred_g = score_g_all[bi] >= thresholds_g[key]
                records[f"{store}_g"].append(
                    float(np.sum((yb == 1) & pred_g) / n_pos)
                )
            if score_l_all is not None and key in thresholds_l:
                pred_l = score_l_all[bi] >= thresholds_l[key]
                records[f"{store}_l"].append(
                    float(np.sum((yb == 1) & pred_l) / n_pos)
                )

    def ci(vals):
        if not vals:
            return None
        a = np.asarray(vals, dtype=float)
        return {
            "mean": float(np.mean(a)),
            "ci95": [float(np.quantile(a, 0.025)), float(np.quantile(a, 0.975))],
            "valid": int(len(a)),
        }

    return {k: ci(v) for k, v in records.items()}


def cluster_bootstrap(y: np.ndarray, pg: np.ndarray, pl: np.ndarray,
                      clusters: np.ndarray, n_boot: int) -> dict:
    unique = pd.unique(clusters)
    by_cluster = {c: np.flatnonzero(clusters == c) for c in unique}
    rng = np.random.default_rng(SEED + 71)
    deltas, graph_aps, linear_aps = [], [], []
    used = 0
    for _ in range(n_boot):
        chosen = rng.choice(unique, len(unique), replace=True)
        idx = np.concatenate([by_cluster[c] for c in chosen])
        if len(np.unique(y[idx])) < 2:
            continue
        ag = average_precision_score(y[idx], pg[idx])
        al = average_precision_score(y[idx], pl[idx])
        graph_aps.append(ag)
        linear_aps.append(al)
        deltas.append(ag - al)
        used += 1

    def q(v, qq):
        return [float(np.quantile(v, qq[0])), float(np.quantile(v, qq[1]))]

    if not deltas:
        return {"status": "not_estimable", "n_clusters": len(unique)}
    return {
        "status": "done",
        "n_clusters": int(len(unique)),
        "cluster_size_median": float(np.median([len(v) for v in by_cluster.values()])),
        "valid_bootstraps": used,
        "graph_ap_mean": float(np.mean(graph_aps)),
        "linear_ap_mean": float(np.mean(linear_aps)),
        "delta_ap_mean": float(np.mean(deltas)),
        "delta_ap_ci95": q(deltas, (0.025, 0.975)),
    }


def train_cv_external(oof: np.lib.npyio.NpzFile, X_int, ext_X, drug: str,
                      view: str, force: bool = False) -> tuple[np.ndarray, dict]:
    safe = safe_name(drug)
    out_path = CV_DIR / f"{safe}__{view}.npz"
    if out_path.exists() and not force:
        with np.load(out_path, allow_pickle=True) as d:
            return d["p_mean"], {"source": "checkpoint", "path": str(out_path)}

    gids = json.loads((CACHE_DIR / "gids.json").read_text(encoding="utf-8"))
    pos = {g: i for i, g in enumerate(gids)}
    idx = np.array([pos[g] for g in oof["gids"].astype(str)], dtype=int)
    y = oof["y"].astype(int)
    fold = oof["fold"].astype(int)
    fold_probs = np.zeros((5, ext_X.shape[0]), dtype=np.float64)

    t0 = time.time()
    for k in range(5):
        train = fold != k
        clf = LogisticRegression(
            C=1.0, class_weight="balanced", max_iter=2000,
            solver="lbfgs", random_state=20261218,
        )
        clf.fit(X_int[idx[train]], y[train])
        fold_probs[k] = clf.predict_proba(ext_X)[:, 1]
        log(f"P0-4a {drug} {view} fold {k + 1}/5 done", "p0_4a")

    p_mean = fold_probs.mean(axis=0)
    tmp = out_path.with_suffix(".tmp.npz")
    np.savez_compressed(
        tmp, drug=drug, view=view, fold_probs=fold_probs, p_mean=p_mean,
        elapsed_seconds=time.time() - t0,
    )
    tmp.replace(out_path)
    return p_mean, {"source": "trained", "elapsed_seconds": time.time() - t0}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--drugs", nargs="*", default=list(DRUG_TITLE))
    ap.add_argument("--st-map", default="", help="Optional CSV with isolate,ST columns.")
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    ap.add_argument("--force-cv", action="store_true")
    ap.add_argument("--out-dir", type=Path, default=None,
                    help="Optional separate output directory for cohort updates.")
    args = ap.parse_args()

    global OUT, PRED_DIR, CV_DIR
    if args.out_dir is not None:
        OUT = args.out_dir
        PRED_DIR = OUT / "external_predictions"
        CV_DIR = OUT / "cv_fold_predictions"
        for d in (OUT, PRED_DIR, CV_DIR):
            d.mkdir(parents=True, exist_ok=True)

    log("loading 300k external evidence", "p0_4a")
    all_npz = sorted((raw_mod.RAW_DIR).glob("*.npz"))
    all_ids = [p.stem for p in all_npz]
    g_all, l_all, available, raw_meta = raw_mod.load_raw_arrays(all_ids)
    valid_ids = [x for x, ok in zip(all_ids, available) if ok]
    g_all = g_all[available]
    l_all = l_all[available]

    labels = count_mod.load_labels(valid_ids)
    st_map = load_st_map(args.st_map)

    log("loading internal sparse presence matrices", "p0_4a")
    Xg_int = load_npz(CACHE_DIR / "graph_presence.npz").tocsr()
    Xl_int = load_npz(CACHE_DIR / "linear_presence.npz").tocsr()

    rows = []
    details = {}
    thresholds_out = {}
    pred_arrays = {}

    for drug in args.drugs:
        if drug not in labels:
            continue
        y0, ids0 = labels[drug]
        keep = np.array([x in set(valid_ids) for x in ids0], dtype=bool)
        ids = [x for x, ok in zip(ids0, keep) if ok]
        y = y0[keep]
        if len(ids) < MIN_TOTAL or int(y.sum()) < MIN_CLASS or int((y == 0).sum()) < MIN_CLASS:
            log(f"skip {drug}: insufficient classes n={len(ids)}", "p0_4a")
            continue

        pos = {x: i for i, x in enumerate(valid_ids)}
        idx = np.array([pos[x] for x in ids], dtype=int)
        Xg = csr_matrix((g_all[idx] > 0).astype(np.uint8))
        Xl = csr_matrix((l_all[idx] > 0).astype(np.uint8))

        oof_path = OOF_DIR / f"{safe_name(drug)}.npz"
        if not oof_path.exists():
            log(f"skip {drug}: frozen OOF not found {oof_path.name}", "p0_4a")
            continue
        oof = np.load(oof_path, allow_pickle=True)

        pg, train_meta_g = train_cv_external(oof, Xg_int, Xg, drug, "graph", args.force_cv)
        pl, train_meta_l = train_cv_external(oof, Xl_int, Xl, drug, "linear", args.force_cv)

        oof_y = oof["y"].astype(int)
        cal_g = fit_platt(oof["graph"].astype(float), oof_y)
        cal_l = fit_platt(oof["linear"].astype(float), oof_y)
        pg_cal = cal_g.predict_proba(pg.reshape(-1, 1))[:, 1]
        pl_cal = cal_l.predict_proba(pl.reshape(-1, 1))[:, 1]

        thr_g_raw, sens_g_oof = threshold_at_sensitivity(oof_y, oof["graph"].astype(float))
        thr_l_raw, sens_l_oof = threshold_at_sensitivity(oof_y, oof["linear"].astype(float))
        oof_g_cal = cal_g.predict_proba(oof["graph"].reshape(-1, 1))[:, 1]
        oof_l_cal = cal_l.predict_proba(oof["linear"].reshape(-1, 1))[:, 1]
        thr_g_cal, sens_g_cal_oof = threshold_at_sensitivity(oof_y, oof_g_cal)
        thr_l_cal, sens_l_cal_oof = threshold_at_sensitivity(oof_y, oof_l_cal)

        thresholds_g = {
            "default_0.5": 0.5,
            "locked_oof_sens80": thr_g_raw,
            "calibrated_oof_sens80": thr_g_cal,
        }
        thresholds_l = {
            "default_0.5": 0.5,
            "locked_oof_sens80": thr_l_raw,
            "calibrated_oof_sens80": thr_l_cal,
        }
        thresholds_out[drug] = {
            "target_oof_sensitivity": TARGET_SENSITIVITY,
            "graph": {
                "raw_threshold": thr_g_raw, "raw_oof_sensitivity": sens_g_oof,
                "calibrated_threshold": thr_g_cal,
                "calibrated_oof_sensitivity": sens_g_cal_oof,
                "calibration_intercept": float(cal_g.intercept_[0]),
                "calibration_slope": float(cal_g.coef_[0, 0]),
            },
            "linear": {
                "raw_threshold": thr_l_raw, "raw_oof_sensitivity": sens_l_oof,
                "calibrated_threshold": thr_l_cal,
                "calibrated_oof_sensitivity": sens_l_cal_oof,
                "calibration_intercept": float(cal_l.intercept_[0]),
                "calibration_slope": float(cal_l.coef_[0, 0]),
            },
            "cv_training": {"graph": train_meta_g, "linear": train_meta_l},
        }

        target_pi = None
        if drug == "meropenem":
            # Strict full Liverpool MEM denominator: 120 R / (120 R + 547 S).
            target_pi = 120.0 / 667.0

        metrics = {
            "n": len(ids), "n_R": int(y.sum()), "n_S": int((y == 0).sum()),
            "graph": {
                "auprc": ap_with_optional_weights(y, pg, None),
                "balanced_auprc": ap_with_optional_weights(y, pg, class_weights(y)),
                "target_prior_auprc": (
                    ap_with_optional_weights(y, pg, class_weights(y, target_pi))
                    if target_pi is not None else None
                ),
                "auroc": float(roc_auc_score(y, pg)),
                "brier": float(brier_score_loss(y, pg)),
                "thresholds": {
                    **evaluate_thresholds(
                        y, pg,
                        {k: thresholds_g[k] for k in ("default_0.5", "locked_oof_sens80")
                         if k in thresholds_g},
                    ),
                    **evaluate_thresholds(
                        y, pg_cal,
                        {"calibrated_oof_sens80": thresholds_g["calibrated_oof_sens80"]}
                        if "calibrated_oof_sens80" in thresholds_g else {},
                    ),
                },
            },
            "linear": {
                "auprc": ap_with_optional_weights(y, pl, None),
                "balanced_auprc": ap_with_optional_weights(y, pl, class_weights(y)),
                "target_prior_auprc": (
                    ap_with_optional_weights(y, pl, class_weights(y, target_pi))
                    if target_pi is not None else None
                ),
                "auroc": float(roc_auc_score(y, pl)),
                "brier": float(brier_score_loss(y, pl)),
                "thresholds": {
                    **evaluate_thresholds(
                        y, pl,
                        {k: thresholds_l[k] for k in ("default_0.5", "locked_oof_sens80")
                         if k in thresholds_l},
                    ),
                    **evaluate_thresholds(
                        y, pl_cal,
                        {"calibrated_oof_sens80": thresholds_l["calibrated_oof_sens80"]}
                        if "calibrated_oof_sens80" in thresholds_l else {},
                    ),
                },
            },
        }
        metrics["delta_auprc"] = metrics["graph"]["auprc"] - metrics["linear"]["auprc"]
        metrics["balanced_delta_auprc"] = (
            metrics["graph"]["balanced_auprc"] - metrics["linear"]["balanced_auprc"]
        )
        if target_pi is not None:
            metrics["target_delta_auprc"] = (
                metrics["graph"]["target_prior_auprc"]
                - metrics["linear"]["target_prior_auprc"]
            )

        boot = isolate_bootstrap(
            y, pg, pl, thresholds_g, thresholds_l, target_pi, args.n_boot,
            pg_cal=pg_cal, pl_cal=pl_cal,
        )
        cluster_y = None
        if st_map:
            clusters = np.array([st_map.get(x, f"__missing__::{x}") for x in ids], dtype=object)
            if np.any(~np.char.startswith(clusters.astype(str), "__missing__")):
                metrics["cluster_bootstrap"] = cluster_bootstrap(
                    y, pg, pl, clusters, args.n_boot
                )
            else:
                metrics["cluster_bootstrap"] = {
                    "status": "not_estimable", "reason": "no ST matched Liverpool IDs"
                }
        else:
            metrics["cluster_bootstrap"] = {
                "status": "not_run", "reason": "ST map not supplied"
            }

        details[drug] = {"metrics": metrics, "isolate_bootstrap": boot}
        pred_arrays[drug] = {
            "isolate": np.array(ids), "y": y,
            "graph_probability": pg, "linear_probability": pl,
            "graph_calibrated_probability": pg_cal,
            "linear_calibrated_probability": pl_cal,
        }

        row = {
            "drug": drug, "drug_display": DRUG_TITLE.get(drug, drug),
            "n": len(ids), "n_R": int(y.sum()), "n_S": int((y == 0).sum()),
            "graph_auprc": metrics["graph"]["auprc"],
            "linear_auprc": metrics["linear"]["auprc"],
            "delta_auprc": metrics["delta_auprc"],
            "graph_balanced_auprc": metrics["graph"]["balanced_auprc"],
            "linear_balanced_auprc": metrics["linear"]["balanced_auprc"],
            "balanced_delta_auprc": metrics["balanced_delta_auprc"],
            "graph_auroc": metrics["graph"]["auroc"],
            "linear_auroc": metrics["linear"]["auroc"],
            "graph_sens_default": metrics["graph"]["thresholds"]["default_0.5"]["sensitivity"],
            "linear_sens_default": metrics["linear"]["thresholds"]["default_0.5"]["sensitivity"],
            "graph_sens_locked": metrics["graph"]["thresholds"].get(
                "locked_oof_sens80", {}).get("sensitivity"),
            "linear_sens_locked": metrics["linear"]["thresholds"].get(
                "locked_oof_sens80", {}).get("sensitivity"),
            "graph_ppv_locked": metrics["graph"]["thresholds"].get(
                "locked_oof_sens80", {}).get("ppv"),
            "linear_ppv_locked": metrics["linear"]["thresholds"].get(
                "locked_oof_sens80", {}).get("ppv"),
            "graph_sens_calibrated": metrics["graph"]["thresholds"].get(
                "calibrated_oof_sens80", {}).get("sensitivity"),
            "linear_sens_calibrated": metrics["linear"]["thresholds"].get(
                "calibrated_oof_sens80", {}).get("sensitivity"),
            "delta_ci_low": boot["delta_ap"]["ci95"][0] if boot.get("delta_ap") else None,
            "delta_ci_high": boot["delta_ap"]["ci95"][1] if boot.get("delta_ap") else None,
            "cluster_status": metrics["cluster_bootstrap"]["status"],
        }
        rows.append(row)
        log(
            f"P0-4a {drug}: n={len(ids)} deltaAP={metrics['delta_auprc']:.4f} "
            f"locked sens G/L={row['graph_sens_locked']:.3f}/{row['linear_sens_locked']:.3f}",
            "p0_4a",
        )

        np.savez_compressed(
            PRED_DIR / f"{safe_name(drug)}.npz",
            drug=drug,
            **pred_arrays[drug],
            thresholds_json=json.dumps(thresholds_out[drug]),
        )
        atomic_json(OUT / "p0_4a_drug_details.json", details)
        atomic_json(OUT / "thresholds.json", thresholds_out)
        save_csv(
            OUT / "p0_4a_drug_metrics_long.csv",
            list(rows[0].keys()) if rows else [],
            rows,
        )

    if rows:
        deltas = np.array([r["delta_auprc"] for r in rows], dtype=float)
        summary = {
            "status": "done",
            "generated_at": time.strftime("%Y-%m-%d %H:%M:%S"),
            "n_drugs": len(rows),
            "sampling_note": (
                "Liverpool isolates were selected through MEM R/S status; "
                "non-MEM drug prevalence is MEM-enriched and macro metrics "
                "are secondary panel summaries."
            ),
            "macro_delta_auprc_mean": float(np.mean(deltas)),
            "macro_delta_auprc_median": float(np.median(deltas)),
            "n_positive_delta": int(np.sum(deltas > 0)),
            "drugs": [r["drug"] for r in rows],
            "target_sensitivity": TARGET_SENSITIVITY,
            "n_bootstrap": args.n_boot,
            "st_map": args.st_map or None,
        }
        atomic_json(OUT / "p0_4a_summary.json", summary)
        log(json.dumps(summary, indent=2), "p0_4a")


if __name__ == "__main__":
    main()
