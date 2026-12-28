#!/usr/bin/env python3
"""P0-8: leakage-free within-fold supervised node selection.

For every frozen endpoint and outer grouped fold, ANOVA F-scores are computed
using only outer-training isolates, the top-k graph nodes are selected, and a
balanced logistic probe is refit.  Outer-test predictions never influence
selection.  This replaces a cohort-wide supervised ranking for the predictive
selection claim; curated CARD selection remains a separate external-knowledge
analysis and is not generated here.
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import json
import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

import numpy as np
from joblib import Parallel, delayed
from scipy.sparse import load_npz
from sklearn.feature_selection import f_classif
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score

from p0_common import CACHE_DIR, OOF_DIR, P0_ROOT, atomic_json, log

OUT = P0_ROOT / "p0_8_within_fold_selection"
PRED_DIR = OUT / "predictions"
OUT.mkdir(parents=True, exist_ok=True)
PRED_DIR.mkdir(parents=True, exist_ok=True)

KS = [50, 100, 500, 1000, 2000, 4128]
SEED = 20261227
_XG = None
_GID_ROW = None


def init_worker() -> None:
    global _XG, _GID_ROW
    _XG = load_npz(CACHE_DIR / "graph_presence.npz").tocsr()
    gids = json.loads((CACHE_DIR / "gids.json").read_text(encoding="utf-8"))
    _GID_ROW = {g: i for i, g in enumerate(gids)}


def safe(s: str) -> str:
    return "".join(ch if ch.isalnum() or ch in "._-=" else "_" for ch in str(s))


def run_unit(drug: str, k: int, gids: np.ndarray, y: np.ndarray, fold: np.ndarray) -> dict:
    path = PRED_DIR / f"{safe(drug)}__k{k}.npz"
    if path.exists():
        try:
            d = np.load(path, allow_pickle=True)
            if len(d["oof"]) == len(y):
                return {"status": "skipped", "drug": drug, "k": k, "ap": float(d["ap"])}
        except Exception:
            pass

    t0 = time.time()
    rows = np.array([_GID_ROW[str(g)] for g in gids], dtype=int)
    oof = np.zeros(len(y), dtype=float)
    selected_counts = []
    for fk in sorted(np.unique(fold)):
        tr, te = fold != fk, fold == fk
        Xtr = _XG[rows[tr]]
        scores, _ = f_classif(Xtr, y[tr])
        scores = np.nan_to_num(scores, nan=-np.inf, posinf=np.finfo(float).max, neginf=-np.inf)
        cols = np.argsort(-scores, kind="stable")[:min(k, Xtr.shape[1])]
        selected_counts.append(len(cols))
        clf = LogisticRegression(C=1.0, solver="lbfgs", class_weight="balanced",
                                 max_iter=2000, random_state=20261218)
        clf.fit(Xtr[:, cols], y[tr])
        oof[te] = clf.predict_proba(_XG[rows[te]][:, cols])[:, 1]
    ap = float(average_precision_score(y, oof))
    tmp = path.with_suffix(".tmp.npz")
    np.savez_compressed(tmp, drug=drug, k=k, y=y, fold=fold, oof=oof, ap=ap,
                        selected_counts=np.array(selected_counts),
                        elapsed_sec=time.time() - t0)
    tmp.replace(path)
    return {"status": "done", "drug": drug, "k": k, "ap": ap,
            "elapsed_sec": time.time() - t0}


def load_frozen() -> dict:
    frozen = {}
    for p in sorted(OOF_DIR.glob("*.npz")):
        d = np.load(p, allow_pickle=True)
        drug = str(d["antibiotic"])
        frozen[drug] = {
            "y": d["y"].astype(int),
            "fold": d["fold"].astype(int),
            "gids": d["gids"],
            "full_ap": float(average_precision_score(d["y"], d["graph"])),
        }
    return frozen


def build_jobs(frozen: dict) -> list[tuple]:
    jobs = []
    for drug, f in frozen.items():
        for k in KS:
            jobs.append((drug, k, f["gids"], f["y"], f["fold"]))
    return jobs


def aggregate_results() -> dict:
    import csv

    frozen = load_frozen()
    rows = []
    by_k = {k: [] for k in KS}
    full = []
    for drug, f in sorted(frozen.items()):
        full.append(f["full_ap"])
        row = {"drug": drug, "n": len(f["y"]), "full_graph_ap": f["full_ap"]}
        for k in KS:
            d = np.load(PRED_DIR / f"{safe(drug)}__k{k}.npz", allow_pickle=True)
            ap = float(d["ap"])
            row[f"within_fold_anova_k{k}_ap"] = ap
            row[f"delta_vs_full_k{k}"] = ap - f["full_ap"]
            by_k[k].append(ap - f["full_ap"])
        rows.append(row)

    csv_path = OUT / "p0_8_within_fold_selection.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)

    rng = np.random.default_rng(SEED)
    summary = {"status": "done", "n_drugs": len(rows),
               "macro_full_graph_ap": float(np.mean(full)), "ks": {}}
    for k, vals in by_k.items():
        arr = np.array(vals)
        boot = [rng.choice(arr, len(arr), replace=True).mean() for _ in range(2000)]
        summary["ks"][str(k)] = {
            "macro_selected_ap": float(np.mean([r[f"within_fold_anova_k{k}_ap"] for r in rows])),
            "mean_delta_vs_full": float(arr.mean()),
            "drug_boot_ci95": [float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))],
            "n_positive": int((arr > 0).sum()),
        }
    atomic_json(OUT / "p0_8_summary.json", summary)
    return summary


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--aggregate-only", action="store_true")
    args = ap.parse_args()

    frozen = load_frozen()
    if not args.aggregate_only:
        jobs = build_jobs(frozen)
        atomic_json(OUT / "design.json", {"n_drugs": len(frozen), "ks": KS,
                                          "selection": "training-fold ANOVA F only",
                                          "seed": SEED})
        log(f"P0-8 jobs={len(jobs)} drugs={len(frozen)}", "p0_8")
        with Parallel(n_jobs=args.workers, initializer=init_worker) as parallel:
            done = 0
            for res in parallel(delayed(run_unit)(*j) for j in jobs):
                done += 1
                if done % 25 == 0 or done == len(jobs):
                    log(f"{done}/{len(jobs)} last={res['drug']} k={res['k']} AP={res.get('ap')}", "p0_8")

    summary = aggregate_results()
    log(f"P0-8 aggregate complete: {summary}", "p0_8")


if __name__ == "__main__":
    main()
