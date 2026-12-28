#!/usr/bin/env python3
"""P0-10: shell/cloud collinearity and conditional predictive gain.

For each frozen endpoint and grouped fold, balanced L2 logistic probes are fit
for persistent (P), shell (S), cloud (C) and their unions.  The key quantities
are conditional deltas such as C | PS = AP(PSC)-AP(PS) and S | PC.  These are
predictive increments, not causal mediation effects.

Because P/S/C columns are disjoint, direct node-wise correlation is not a useful
collinearity measure.  We therefore also report Spearman correlation between
fold-specific shell and cloud burden scores and between out-of-fold predicted
probabilities from the shell-only and cloud-only models.
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import csv
import json
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

import numpy as np
from joblib import Parallel, delayed
from scipy.sparse import load_npz
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score

from p0_common import CACHE_DIR, OOF_DIR, P0_ROOT, atomic_json, groups_for, load_st_map

OUT = P0_ROOT / "p0_10_shell_cloud_condition"
PRED_DIR = OUT / "predictions"
OUT.mkdir(parents=True, exist_ok=True)
PRED_DIR.mkdir(parents=True, exist_ok=True)

ARMS = ["P", "S", "C", "PS", "PC", "SC", "PSC"]
SEED = 20261227
_X = None
_PART = None
_GID_ROW = None


def init_worker() -> None:
    global _X, _PART, _GID_ROW
    _X = load_npz(CACHE_DIR / "graph_presence.npz").tocsr()
    _PART = np.load(CACHE_DIR / "node_partition.npy", allow_pickle=True)
    gids = json.loads((CACHE_DIR / "gids.json").read_text(encoding="utf-8"))
    _GID_ROW = {g: i for i, g in enumerate(gids)}


def safe(s: str) -> str:
    return "".join(ch if ch.isalnum() or ch in "._-=" else "_" for ch in str(s))


def arm_cols(arm: str) -> np.ndarray:
    wanted = set(arm)
    mask = np.array([str(p)[0].upper() in wanted for p in _PART])
    return np.flatnonzero(mask)


def fit_arm(drug: str, arm: str, gids: np.ndarray, y: np.ndarray, fold: np.ndarray) -> dict:
    path = PRED_DIR / f"{safe(drug)}__{arm}.npz"
    if path.exists():
        d = np.load(path, allow_pickle=True)
        if len(d["oof"]) == len(y):
            return {"drug": drug, "arm": arm, "ap": float(d["ap"]), "status": "skipped"}

    rows = np.array([_GID_ROW[str(g)] for g in gids], dtype=int)
    cols = arm_cols(arm)
    oof = np.zeros(len(y), dtype=float)
    for fk in sorted(np.unique(fold)):
        tr, te = fold != fk, fold == fk
        clf = LogisticRegression(C=1.0, solver="lbfgs", class_weight="balanced",
                                 max_iter=2000, random_state=20261218)
        clf.fit(_X[rows[tr]][:, cols], y[tr])
        oof[te] = clf.predict_proba(_X[rows[te]][:, cols])[:, 1]
    ap = float(average_precision_score(y, oof))
    tmp = path.with_suffix(".tmp.npz")
    np.savez_compressed(tmp, drug=drug, arm=arm, y=y, fold=fold, oof=oof, ap=ap,
                        n_columns=len(cols))
    tmp.replace(path)
    return {"drug": drug, "arm": arm, "ap": ap, "status": "done", "n_columns": len(cols)}


def paired_ci(y: np.ndarray, a: np.ndarray, b: np.ndarray, seed: int,
              n_boot: int = 1000) -> list[float]:
    rng = np.random.default_rng(seed)
    i1, i0 = np.flatnonzero(y == 1), np.flatnonzero(y == 0)
    vals = []
    for _ in range(n_boot):
        idx = np.concatenate([rng.choice(i1, len(i1), replace=True),
                              rng.choice(i0, len(i0), replace=True)])
        vals.append(average_precision_score(y[idx], a[idx]) -
                    average_precision_score(y[idx], b[idx]))
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return [float(lo), float(hi)]


def load_drugs() -> dict:
    drugs = {}
    for p in sorted(OOF_DIR.glob("*.npz")):
        d = np.load(p, allow_pickle=True)
        drugs[str(d["antibiotic"])] = d
    return drugs


def build_jobs(drugs: dict) -> list[tuple]:
    jobs = []
    for drug, d in drugs.items():
        for arm in ARMS:
            jobs.append((drug, arm, d["gids"], d["y"].astype(int), d["fold"].astype(int)))
    return jobs


def aggregate_results() -> dict:
    drugs = load_drugs()
    gid_list = json.loads((CACHE_DIR / "gids.json").read_text(encoding="utf-8"))
    gid_row = {g: i for i, g in enumerate(gid_list)}
    Xall = load_npz(CACHE_DIR / "graph_presence.npz").tocsr()
    part = np.load(CACHE_DIR / "node_partition.npy", allow_pickle=True).astype(str)
    shell_cols = part == "shell"
    cloud_cols = part == "cloud"

    rows = []
    condition_deltas = {
        "S_given_P": ("PS", "P"),
        "C_given_P": ("PC", "P"),
        "C_given_PS": ("PSC", "PS"),
        "S_given_PC": ("PSC", "PC"),
        "SC_given_P": ("PSC", "P"),
    }
    macro = {k: [] for k in condition_deltas}
    for di, (drug, d) in enumerate(sorted(drugs.items())):
        y = d["y"].astype(int)
        preds, aps = {}, {}
        for arm in ARMS:
            z = np.load(PRED_DIR / f"{safe(drug)}__{arm}.npz", allow_pickle=True)
            preds[arm] = z["oof"].astype(float)
            aps[arm] = float(z["ap"])
        row = {"drug": drug, "n": len(y), **{f"ap_{a}": aps[a] for a in ARMS}}
        for name, (full, base) in condition_deltas.items():
            delta = aps[full] - aps[base]
            macro[name].append(delta)
            ci = paired_ci(y, preds[full], preds[base], SEED + di * 20 + len(name))
            row[f"delta_{name}"] = delta
            row[f"ci_low_{name}"] = ci[0]
            row[f"ci_high_{name}"] = ci[1]

        rows_idx = np.array([gid_row[str(g)] for g in d["gids"]])
        X = Xall[rows_idx]
        shell_burden = np.asarray(X[:, shell_cols].sum(axis=1)).ravel()
        cloud_burden = np.asarray(X[:, cloud_cols].sum(axis=1)).ravel()
        row["spearman_shell_cloud_burden"] = float(spearmanr(shell_burden, cloud_burden).statistic)
        row["spearman_s_cloud_oof"] = float(spearmanr(preds["S"], preds["C"]).statistic)
        row["spearman_ps_c_oof"] = float(spearmanr(preds["PS"], preds["C"]).statistic)
        rows.append(row)

    csv_path = OUT / "p0_10_condition_gains.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)

    rng = np.random.default_rng(SEED + 999)
    summary = {"status": "done", "n_drugs": len(rows), "macro_ap": {
        a: float(np.mean([r[f"ap_{a}"] for r in rows])) for a in ARMS}}
    for name, vals in macro.items():
        arr = np.array(vals)
        boot = [rng.choice(arr, len(arr), replace=True).mean() for _ in range(2000)]
        summary[name] = {
            "mean_delta": float(arr.mean()),
            "drug_boot_ci95": [float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))],
            "n_positive": int((arr > 0).sum()),
        }
    for key in ["spearman_shell_cloud_burden", "spearman_s_cloud_oof", "spearman_ps_c_oof"]:
        summary[key + "_median"] = float(np.median([r[key] for r in rows]))
        summary[key + "_iqr"] = [float(np.percentile([r[key] for r in rows], 25)),
                                 float(np.percentile([r[key] for r in rows], 75))]
    atomic_json(OUT / "p0_10_summary.json", summary)
    return summary


def main() -> None:
    drugs = load_drugs()
    jobs = build_jobs(drugs)
    atomic_json(OUT / "design.json", {
        "arms": ARMS,
        "partition_counts": {k: int((np.load(CACHE_DIR / "node_partition.npy",
                                             allow_pickle=True).astype(str) == k).sum())
                             for k in ["persistent", "shell", "cloud"]},
        "note": "Predictive conditional increments; not causal mediation.",
    })

    with Parallel(n_jobs=6, initializer=init_worker) as parallel:
        done = 0
        for res in parallel(delayed(fit_arm)(*j) for j in jobs):
            done += 1
            if done % 25 == 0 or done == len(jobs):
                print(f"{done}/{len(jobs)} {res['drug']} {res['arm']} AP={res['ap']:.4f}", flush=True)

    summary = aggregate_results()
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
