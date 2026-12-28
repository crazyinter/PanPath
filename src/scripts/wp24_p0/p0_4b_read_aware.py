#!/usr/bin/env python3
"""P0-4b: depth-matched read-aware models for low-depth external reads.

P0-4/P0-4a apply models trained on complete assembly presence to sparse
300k-read evidence.  This script instead trains and cross-validates on the
existing 300k-pair simulated-read count matrices (``full_evidence``), matching
the deployment depth and missing-coordinate mechanism.

Representations:

* ``binary``: ``1[assigned_read_count > 0]``;
* ``log_count``: standardized ``log1p(assigned_read_count)``.

For every drug/view/representation/fold, external Liverpool predictions and
internal out-of-fold predictions are checkpointed.  Thresholds and Platt
calibration are learned only from internal OOF predictions, never from the
Liverpool labels.
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix, issparse, load_npz, save_npz
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import brier_score_loss, roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from p0_common import CACHE_DIR, EVID_DIR, OOF_DIR, P0_ROOT, atomic_json, log, save_csv
import p0_4_count_depth as count_mod
import p0_4_raw_predict as raw_mod
import p0_4a_external_panel as panel

OUT = P0_ROOT / "p0_4b_read_aware"
CKPT = OUT / "predictions"
FEATURE_CACHE = CACHE_DIR / "p0_4b_read_counts"
CKPT.mkdir(parents=True, exist_ok=True)
FEATURE_CACHE.mkdir(parents=True, exist_ok=True)

SEED = 20261227
TARGET_SENSITIVITY = 0.80
DEFAULT_DRUGS = ["meropenem"]


def build_internal_count_matrix(view: str, gids: list[str]) -> csr_matrix:
    cache_path = FEATURE_CACHE / f"{view}_counts.npz"
    if cache_path.exists():
        log(f"loading cached {view} read-count matrix", "p0_4b")
        return load_npz(cache_path).tocsr()

    evidence_dir = EVID_DIR / "full_evidence"
    rows, cols, data = [], [], []
    n_nodes = 22319
    t0 = time.time()
    for i, gid in enumerate(gids):
        path = evidence_dir / f"{gid}.npz"
        if not path.exists():
            raise FileNotFoundError(path)
        with np.load(path, allow_pickle=True) as d:
            counts = d[f"{view}_reads"].astype(np.int32)
        hit = np.flatnonzero(counts > 0)
        rows.append(np.full(len(hit), i, dtype=np.int32))
        cols.append(hit.astype(np.int32))
        data.append(counts[hit])
        if (i + 1) % 1000 == 0:
            log(f"{view}: cached {i + 1}/{len(gids)} in {time.time()-t0:.0f}s", "p0_4b")

    mat = csr_matrix(
        (np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))),
        shape=(len(gids), n_nodes),
        dtype=np.float32,
    )
    tmp = cache_path.with_suffix(".tmp.npz")
    save_npz(tmp, mat)
    tmp.replace(cache_path)
    return mat


def transform(counts: csr_matrix, representation: str) -> csr_matrix:
    if representation == "binary":
        # Do not cast raw counts to uint8: counts >255 would wrap around.
        if issparse(counts):
            x = counts.copy()
            x.data = np.ones_like(x.data, dtype=np.uint8)
            return x
        return (np.asarray(counts) > 0).astype(np.uint8)
    if representation == "log_count":
        x = counts.copy().astype(np.float32)
        x.data = np.log1p(x.data)
        return x
    raise ValueError(representation)


def make_model(representation: str):
    lr = LogisticRegression(
        C=1.0, class_weight="balanced", max_iter=2000,
        solver="lbfgs", random_state=20261218,
    )
    if representation == "log_count":
        return make_pipeline(StandardScaler(with_mean=False), lr)
    return lr


def fit_predict_unit(drug: str, view: str, representation: str,
                     oof, x_int_count, x_ext_count, gid_pos: dict,
                     ext_ids: list[str], force: bool = False) -> dict:
    safe = panel.safe_name(drug)
    path = CKPT / f"{safe}__{view}__{representation}.npz"
    if path.exists() and not force:
        with np.load(path, allow_pickle=True) as d:
            return {
                "oof": d["oof"], "external": d["external"],
                "internal_idx": d["internal_idx"], "external_ids": d["external_ids"],
                "source": "checkpoint",
            }

    internal_idx = np.array(
        [gid_pos[g] for g in oof["gids"].astype(str)], dtype=int
    )
    y = oof["y"].astype(int)
    fold = oof["fold"].astype(int)
    x_int = transform(x_int_count[internal_idx], representation)
    x_ext = transform(x_ext_count, representation)

    oof_pred = np.zeros(len(y), dtype=np.float64)
    ext_folds = np.zeros((5, x_ext.shape[0]), dtype=np.float64)
    t0 = time.time()
    for k in range(5):
        tr, te = fold != k, fold == k
        model = make_model(representation)
        model.fit(x_int[tr], y[tr])
        oof_pred[te] = model.predict_proba(x_int[te])[:, 1]
        ext_folds[k] = model.predict_proba(x_ext)[:, 1]
        log(f"P0-4b {drug} {view} {representation} fold {k+1}/5", "p0_4b")

    external = ext_folds.mean(axis=0)
    tmp = path.with_suffix(".tmp.npz")
    np.savez_compressed(
        tmp,
        drug=drug, view=view, representation=representation,
        internal_idx=internal_idx, external_ids=np.array(ext_ids),
        y=y, oof=oof_pred, external=external, fold_probs=ext_folds,
        elapsed_seconds=time.time() - t0,
    )
    tmp.replace(path)
    return {
        "oof": oof_pred, "external": external,
        "internal_idx": internal_idx, "external_ids": np.array(ext_ids),
        "source": "trained",
    }


def evaluate(y_ext: np.ndarray, p_ext: np.ndarray,
             y_oof: np.ndarray, p_oof: np.ndarray,
             target_pi: float | None) -> tuple[dict, dict]:
    cal = panel.fit_platt(p_oof, y_oof)
    p_oof_cal = cal.predict_proba(p_oof.reshape(-1, 1))[:, 1]
    p_ext_cal = cal.predict_proba(p_ext.reshape(-1, 1))[:, 1]

    raw_thr, raw_oof_sens = panel.threshold_at_sensitivity(y_oof, p_oof)
    # Platt scaling is monotone and cannot change threshold decisions.  Keep
    # the decision cutoff in the original score space; report its transformed
    # probability only for interpretation.  Near-separated models can collapse
    # all low raw scores to the same calibrated probability, so flag that case.
    cal_thr = float(cal.predict_proba(np.array([[raw_thr]]))[0, 1])
    min_cal_pos = float(np.min(p_oof_cal[y_oof == 1]))
    calibration_degenerate = bool(cal_thr <= min_cal_pos + 1e-15)
    thresholds = {
        "default_0.5": 0.5,
        "locked_oof_sens80": raw_thr,
    }
    metrics = {
        "auprc": panel.ap_with_optional_weights(y_ext, p_ext, None),
        "balanced_auprc": panel.ap_with_optional_weights(
            y_ext, p_ext, panel.class_weights(y_ext)
        ),
        "target_prior_auprc": (
            panel.ap_with_optional_weights(
                y_ext, p_ext, panel.class_weights(y_ext, target_pi)
            ) if target_pi is not None else None
        ),
        "auroc": float(roc_auc_score(y_ext, p_ext)),
        "brier": float(brier_score_loss(y_ext, p_ext)),
        "thresholds": panel.evaluate_thresholds(y_ext, p_ext, thresholds),
        "calibration": {
            "intercept": float(cal.intercept_[0]),
            "slope": float(cal.coef_[0, 0]),
            "threshold_probability_display_only": cal_thr,
            "degenerate_low_probability_ties": calibration_degenerate,
            "note": (
                "Platt scaling does not alter monotone threshold decisions; "
                "the locked cutoff remains in original model-score space."
            ),
        },
        "oof_threshold": raw_thr,
        "oof_sensitivity_at_threshold": raw_oof_sens,
    }
    return metrics, thresholds, p_ext_cal


def paired_view_bootstrap(y, pg, pl, thresholds_g, thresholds_l, target_pi, n_boot):
    return panel.isolate_bootstrap(
        y, pg, pl, thresholds_g, thresholds_l, target_pi, n_boot
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--drugs", nargs="*", default=DEFAULT_DRUGS)
    ap.add_argument("--representations", nargs="*", default=["binary", "log_count"])
    ap.add_argument("--n-boot", type=int, default=2000)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--out-dir", type=Path, default=None,
                    help="Optional separate output/checkpoint directory.")
    args = ap.parse_args()

    global OUT, CKPT
    if args.out_dir is not None:
        OUT = args.out_dir
        CKPT = OUT / "predictions"
        CKPT.mkdir(parents=True, exist_ok=True)

    gids = json.loads((CACHE_DIR / "gids.json").read_text(encoding="utf-8"))
    gid_pos = {g: i for i, g in enumerate(gids)}
    xg_int = build_internal_count_matrix("g", gids)
    xl_int = build_internal_count_matrix("l", gids)

    all_npz = sorted(raw_mod.RAW_DIR.glob("*.npz"))
    all_ids = [p.stem for p in all_npz]
    g_ext_raw, l_ext_raw, available, _ = raw_mod.load_raw_arrays(all_ids)
    ext_valid_ids = [x for x, ok in zip(all_ids, available) if ok]
    g_ext = csr_matrix(g_ext_raw[available].astype(np.float32))
    l_ext = csr_matrix(l_ext_raw[available].astype(np.float32))
    ext_pos = {x: i for i, x in enumerate(ext_valid_ids)}

    labels = count_mod.load_labels(ext_valid_ids)
    rows = []
    details = {}

    for drug in args.drugs:
        if drug not in labels:
            continue
        y0, ids0 = labels[drug]
        ids = [x for x in ids0 if x in ext_pos]
        keep = np.array([x in ext_pos for x in ids0], dtype=bool)
        ids = [x for x, ok in zip(ids0, keep) if ok]
        y_ext = y0[keep]
        if len(ids) < 40 or min(int(y_ext.sum()), int((y_ext == 0).sum())) < 10:
            log(f"skip {drug}: insufficient external classes", "p0_4b")
            continue
        ext_idx = np.array([ext_pos[x] for x in ids], dtype=int)

        oof_path = OOF_DIR / f"{panel.safe_name(drug)}.npz"
        if not oof_path.exists():
            log(f"skip {drug}: missing OOF", "p0_4b")
            continue
        oof = np.load(oof_path, allow_pickle=True)
        target_pi = 120.0 / 667.0 if drug == "meropenem" else None

        unit = {}
        for rep in args.representations:
            for view, x_int, x_ext_all in [
                ("graph", xg_int, g_ext), ("linear", xl_int, l_ext)
            ]:
                x_ext = x_ext_all[ext_idx]
                unit[(rep, view)] = fit_predict_unit(
                    drug, view, rep, oof, x_int, x_ext, gid_pos, ids, args.force
                )

        drug_detail = {"n": len(ids), "n_R": int(y_ext.sum()), "n_S": int((y_ext == 0).sum())}
        for rep in args.representations:
            pg = unit[(rep, "graph")]["external"]
            pl = unit[(rep, "linear")]["external"]
            yg_oof = oof["y"].astype(int)
            mg, tg, pg_cal = evaluate(
                y_ext, pg, yg_oof, unit[(rep, "graph")]["oof"], target_pi
            )
            ml, tl, pl_cal = evaluate(
                y_ext, pl, yg_oof, unit[(rep, "linear")]["oof"], target_pi
            )
            boot = panel.isolate_bootstrap(
                y_ext, pg, pl, tg, tl, target_pi, args.n_boot,
                pg_cal=pg_cal, pl_cal=pl_cal,
            )
            delta = mg["auprc"] - ml["auprc"]
            drug_detail[rep] = {
                "graph": mg, "linear": ml,
                "delta_auprc": delta,
                "balanced_delta_auprc": mg["balanced_auprc"] - ml["balanced_auprc"],
                "paired_bootstrap": boot,
            }
            if target_pi is not None:
                drug_detail[rep]["target_delta_auprc"] = (
                    mg["target_prior_auprc"] - ml["target_prior_auprc"]
                )
            rows.append({
                "drug": drug, "representation": rep,
                "n": len(ids), "n_R": int(y_ext.sum()), "n_S": int((y_ext == 0).sum()),
                "graph_auprc": mg["auprc"], "linear_auprc": ml["auprc"],
                "delta_auprc": delta,
                "graph_balanced_auprc": mg["balanced_auprc"],
                "linear_balanced_auprc": ml["balanced_auprc"],
                "graph_sens_default": mg["thresholds"]["default_0.5"]["sensitivity"],
                "linear_sens_default": ml["thresholds"]["default_0.5"]["sensitivity"],
                "graph_sens_locked": mg["thresholds"]["locked_oof_sens80"]["sensitivity"],
                "linear_sens_locked": ml["thresholds"]["locked_oof_sens80"]["sensitivity"],
                "graph_ppv_locked": mg["thresholds"]["locked_oof_sens80"]["ppv"],
                "linear_ppv_locked": ml["thresholds"]["locked_oof_sens80"]["ppv"],
                "delta_ci_low": boot["delta_ap"]["ci95"][0],
                "delta_ci_high": boot["delta_ap"]["ci95"][1],
            })
            log(
                f"P0-4b {drug} {rep}: AP G/L={mg['auprc']:.4f}/{ml['auprc']:.4f}, "
                f"locked sens={rows[-1]['graph_sens_locked']:.3f}/"
                f"{rows[-1]['linear_sens_locked']:.3f}",
                "p0_4b",
            )

        details[drug] = drug_detail
        atomic_json(OUT / "p0_4b_details.json", details)
        save_csv(
            OUT / "p0_4b_metrics_long.csv",
            list(rows[0].keys()) if rows else [],
            rows,
        )

    atomic_json(OUT / "p0_4b_summary.json", {
        "status": "done" if rows else "no_rows",
        "generated_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "drugs": args.drugs,
        "representations": args.representations,
        "target_oof_sensitivity": TARGET_SENSITIVITY,
        "n_bootstrap": args.n_boot,
        "note": "Trained on 300k simulated-read count features; external evidence is exact 300k real-read remapping.",
    })


if __name__ == "__main__":
    main()
