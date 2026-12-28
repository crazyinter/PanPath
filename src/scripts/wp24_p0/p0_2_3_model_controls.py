#!/usr/bin/env python3
"""P0-2/P0-3 resumable model controls.

P0-2 separates training-fold-only prevalence selection from transductive
cohort-wide prevalence masks.  P0-3 adds equal-dimension random, MG-stratum
matched and equal-budget partition controls.

Every drug x selection unit writes one NPZ with OOF probabilities.  Existing
units are skipped, so interruption/restart continues at unit granularity.
Parallel workers are CPU processes because the installed GPU environment has
no RAPIDS/cuML and sklearn sparse logistic regression is the reference solver.
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import csv
import json
import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=UserWarning)

import numpy as np
from scipy.sparse import load_npz
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score
from sklearn.model_selection import StratifiedGroupKFold
from joblib import Parallel, delayed

from p0_common import (
    CACHE_DIR,
    OOF_DIR,
    P0_ROOT,
    atomic_json,
    groups_for,
    load_st_map,
    log,
)

OUT = P0_ROOT / "p0_2_3_dimension_prevalence"
PRED_DIR = OUT / "predictions"
PROGRESS = OUT / "progress.json"
OUT.mkdir(parents=True, exist_ok=True)
PRED_DIR.mkdir(parents=True, exist_ok=True)

N_NODES = 22319
FRACTIONS = [0.05, 0.10, 0.20, 0.30, 0.40, 0.90]
K_MG = 4128  # number of graph nodes ever active through l_reads; MG CDS count is 4340
K_PARTITION = 2000
RANDOM_SEEDS = list(range(1, 21))
PARTITION_SEEDS = list(range(1, 6))
PARTITIONS = ["persistent", "shell", "cloud"]

_XG = None
_XL = None
_PART = None
_GPREV = None
_LPREV = None
_STRATA = None


def _init_worker() -> None:
    global _XG, _XL, _PART, _GPREV, _LPREV, _STRATA
    _XG = load_npz(CACHE_DIR / "graph_presence.npz").tocsr()
    _XL = load_npz(CACHE_DIR / "linear_presence.npz").tocsr()
    _PART = np.load(CACHE_DIR / "node_partition.npy", allow_pickle=True)
    _GPREV = np.load(CACHE_DIR / "graph_prevalence.npy")
    _LPREV = np.load(CACHE_DIR / "linear_prevalence.npy")
    decile = np.clip((_GPREV * 10).astype(int), 0, 9)
    _STRATA = np.array([f"{p}__d{d}" for p, d in zip(_PART, decile)])


def safe_name(s: str) -> str:
    return "".join(ch if ch.isalnum() or ch in "._-=" else "_" for ch in str(s))


def topk_mean(Xtr, k: int) -> np.ndarray:
    means = np.asarray(Xtr.mean(axis=0)).ravel()
    return np.argsort(-means, kind="stable")[:k]


def matched_mg_columns(seed: int, k: int = K_MG) -> np.ndarray:
    """Sample graph nodes matching MG-active partition x prevalence strata."""
    rng = np.random.default_rng(20261225 + seed)
    target_idx = np.flatnonzero(_LPREV > 0)
    target_strata = _STRATA[target_idx]
    strata, counts = np.unique(target_strata, return_counts=True)
    weights = counts / counts.sum()
    raw = weights * k
    ks = np.floor(raw).astype(int)
    remainder = k - int(ks.sum())
    order = np.argsort(-(raw - ks), kind="stable")
    for j in range(remainder):
        ks[order[j]] += 1

    chosen = []
    for stratum, kk in zip(strata, ks):
        pool = np.flatnonzero(_STRATA == stratum)
        if len(pool) >= kk:
            sel = rng.choice(pool, size=kk, replace=False)
        else:
            sel = rng.choice(pool, size=kk, replace=True)
        chosen.append(sel)
    cols = np.concatenate(chosen)
    rng.shuffle(cols)
    return cols[:k]


def partition_random_columns(partition: str, seed: int, k: int) -> np.ndarray:
    rng = np.random.default_rng(20261225 + 1000 * PARTITIONS.index(partition) + seed)
    pool = np.flatnonzero(_PART == partition)
    return rng.choice(pool, size=min(k, len(pool)), replace=False)


def fixed_random_columns(seed: int, k: int) -> np.ndarray:
    rng = np.random.default_rng(20261225 + seed)
    return rng.permutation(N_NODES)[:k]


def global_prevalence_columns(frac: float) -> np.ndarray:
    k = int(np.ceil(frac * N_NODES))
    return np.argsort(-_GPREV, kind="stable")[:k]


def fit_oof(rows: np.ndarray, y: np.ndarray, fold: np.ndarray,
            feature: str, rule: str, k: int | None,
            fixed_cols: np.ndarray | None) -> dict:
    X = _XG if feature == "graph" else _XL
    oof = np.zeros(len(y), dtype=np.float64)
    n_iter = []
    converged = True
    fold_ids = sorted(np.unique(fold))
    for fk in fold_ids:
        tr, te = fold != fk, fold == fk
        cols = fixed_cols
        if cols is None and rule == "train_prevalence":
            if k is None:
                raise ValueError("train_prevalence requires k")
            cols = topk_mean(X[rows[tr]], k)
        if cols is None:
            cols = np.arange(N_NODES)
        clf = LogisticRegression(
            C=1.0, class_weight="balanced", max_iter=2000,
            solver="lbfgs", random_state=20261218,
        )
        clf.fit(X[rows[tr]][:, cols], y[tr])
        oof[te] = clf.predict_proba(X[rows[te]][:, cols])[:, 1]
        n_iter.append(int(np.max(clf.n_iter_)))
        converged = converged and bool(np.all(clf.n_iter_ < 2000))
    ap = float(average_precision_score(y, oof))
    return {
        "ap": ap,
        "oof": oof,
        "n_iter_max": max(n_iter) if n_iter else 0,
        "converged": converged,
        "n_folds": len(fold_ids),
        "n_columns": int(len(cols)),
    }


def unit_path(prefix: str, drug: str, unit_id: str) -> Path:
    d = PRED_DIR / safe_name(prefix)
    d.mkdir(parents=True, exist_ok=True)
    return d / f"{safe_name(drug)}__{safe_name(unit_id)}.npz"


def run_unit(task: dict) -> dict:
    path = unit_path(task["prefix"], task["drug"], task["unit_id"])
    if path.exists():
        try:
            d = np.load(path, allow_pickle=True)
            if "oof" in d and "ap" in d:
                return {"status": "skipped", "path": str(path),
                        "drug": task["drug"], "unit_id": task["unit_id"],
                        "ap": float(d["ap"])}
        except Exception:
            pass

    t0 = time.time()
    res = fit_oof(
        task["rows"], task["y"], task["fold"], task["feature"],
        task["rule"], task.get("k"), task.get("fixed_cols"),
    )
    tmp = path.with_suffix(".tmp.npz")
    np.savez_compressed(
        tmp,
        drug=task["drug"], unit_id=task["unit_id"],
        y=task["y"], fold=task["fold"], rows=task["rows"],
        oof=res["oof"], ap=res["ap"], n_columns=res["n_columns"],
        converged=res["converged"], n_iter_max=res["n_iter_max"],
        elapsed_sec=time.time() - t0,
    )
    tmp.replace(path)
    return {"status": "done", "path": str(path), "drug": task["drug"],
            "unit_id": task["unit_id"], "ap": res["ap"],
            "n_columns": res["n_columns"], "converged": res["converged"],
            "elapsed_sec": time.time() - t0}


def copy_frozen_units() -> list[dict]:
    """Standardize frozen graph/linear OOF predictions without refitting."""
    jobs = []
    for npz in sorted(OOF_DIR.glob("*.npz")):
        d = np.load(npz, allow_pickle=True)
        drug = str(d["antibiotic"])
        for feature, key in [("graph", "graph"), ("linear", "linear")]:
            path = unit_path("old33", drug, f"frozen_{feature}")
            if not path.exists():
                tmp = path.with_suffix(".tmp.npz")
                np.savez_compressed(
                    tmp, drug=drug, unit_id=f"frozen_{feature}",
                    y=d["y"].astype(int), fold=d["fold"].astype(int),
                    oof=d[key].astype(float),
                    ap=float(average_precision_score(d["y"], d[key])),
                    n_columns=N_NODES, converged=True, n_iter_max=-1,
                    elapsed_sec=0.0, rows=np.array([], dtype=int),
                )
                tmp.replace(path)
    return jobs


def old_tasks(gid_row: dict[str, int]) -> list[dict]:
    tasks = []
    for npz in sorted(OOF_DIR.glob("*.npz")):
        d = np.load(npz, allow_pickle=True)
        drug = str(d["antibiotic"])
        rows = np.array([gid_row[str(g)] for g in d["gids"]], dtype=int)
        y = d["y"].astype(int)
        fold = d["fold"].astype(int)
        common = {"prefix": "old33", "drug": drug, "rows": rows, "y": y, "fold": fold}

        for frac in FRACTIONS:
            k = int(np.ceil(frac * N_NODES))
            tasks.append({**common, "unit_id": f"trainprev_f{frac:.2f}_k{k}",
                          "feature": "graph", "rule": "train_prevalence", "k": k})
            cols = global_prevalence_columns(frac)
            tasks.append({**common, "unit_id": f"globalprev_f{frac:.2f}_k{k}",
                          "feature": "graph", "rule": "fixed", "k": k,
                          "fixed_cols": cols})

        for seed in RANDOM_SEEDS:
            cols = fixed_random_columns(seed, K_MG)
            tasks.append({**common, "unit_id": f"random_k{K_MG}_s{seed:02d}",
                          "feature": "graph", "rule": "fixed", "k": K_MG,
                          "fixed_cols": cols})
            mcols = matched_mg_columns(seed, K_MG)
            tasks.append({**common, "unit_id": f"mgmatched_k{K_MG}_s{seed:02d}",
                          "feature": "graph", "rule": "fixed", "k": K_MG,
                          "fixed_cols": mcols})

        for part in PARTITIONS:
            for seed in PARTITION_SEEDS:
                cols = partition_random_columns(part, seed, K_PARTITION)
                tasks.append({
                    **common,
                    "unit_id": f"partrand_{part[:1]}_k{K_PARTITION}_s{seed}",
                    "feature": "graph", "rule": "fixed", "k": len(cols),
                    "fixed_cols": cols,
                })
    return tasks


def canonical_tasks(gids: list[str], gid_row: dict[str, int],
                    st_map: dict[str, str]) -> list[dict]:
    """Strict deduplicated merged endpoints for synonym groups."""
    pair_csv = P0_ROOT / "p0_1_endpoints" / "canonical_clean_pairs_strict.csv"
    if not pair_csv.exists():
        return []
    wanted = {
        "canonical_amc": "amoxicillin/clavulanic acid",
        "canonical_tmp_smx": "trimethoprim/sulfamethoxazole",
    }
    by_drug = {v: {"gid": [], "y": []} for v in wanted.values()}
    with pair_csv.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r["canonical_drug"] in by_drug and r["genome_id"] in gid_row:
                bucket = by_drug[r["canonical_drug"]]
                bucket["gid"].append(r["genome_id"])
                bucket["y"].append(1 if r["label"] == "R" else 0)

    tasks = []
    for unit_drug, canonical in wanted.items():
        bucket = by_drug[canonical]
        gids_d = bucket["gid"]
        y = np.array(bucket["y"], dtype=int)
        rows = np.array([gid_row[g] for g in gids_d], dtype=int)
        groups = groups_for(gids_d, st_map)
        splitter = StratifiedGroupKFold(n_splits=5, shuffle=True,
                                        random_state=20261218)
        fold = np.zeros(len(y), dtype=int)
        for fk, (_tr, te) in enumerate(splitter.split(rows, y, groups)):
            fold[te] = fk
        common = {"prefix": "canonical", "drug": unit_drug,
                  "rows": rows, "y": y, "fold": fold}
        tasks.append({**common, "unit_id": "graph_full", "feature": "graph",
                      "rule": "full", "k": None, "fixed_cols": None})
        tasks.append({**common, "unit_id": "linear_full", "feature": "linear",
                      "rule": "full", "k": None, "fixed_cols": None})
        for frac in FRACTIONS:
            k = int(np.ceil(frac * N_NODES))
            tasks.append({**common, "unit_id": f"trainprev_f{frac:.2f}_k{k}",
                          "feature": "graph", "rule": "train_prevalence", "k": k})
    return tasks


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--no-canonical", action="store_true")
    ap.add_argument("--limit", type=int, default=0,
                    help="debug only: limit number of pending units")
    args = ap.parse_args()

    _init_worker()
    gids = json.loads((CACHE_DIR / "gids.json").read_text(encoding="utf-8"))
    gid_row = {g: i for i, g in enumerate(gids)}
    st_map = load_st_map()

    copy_frozen_units()
    tasks = old_tasks(gid_row)
    if not args.no_canonical:
        tasks += canonical_tasks(gids, gid_row, st_map)

    pending = []
    for t in tasks:
        p = unit_path(t["prefix"], t["drug"], t["unit_id"])
        if not p.exists():
            pending.append(t)
    if args.limit:
        pending = pending[:args.limit]

    atomic_json(PROGRESS, {
        "total_units": len(tasks), "existing": len(tasks) - len(pending),
        "pending": len(pending), "workers": args.workers,
        "started_at": time.strftime("%Y-%m-%d %H:%M:%S"),
    })
    log(f"P0-2/3 units total={len(tasks)} pending={len(pending)} "
        f"workers={args.workers}", "p0_2_3")

    t0 = time.time()
    done = 0
    converged_false = 0
    # loky initializer loads sparse matrices once per worker.  Generator mode
    # reports units as they finish instead of waiting for the full task list.
    with Parallel(n_jobs=args.workers, verbose=0, return_as="generator",
                  initializer=_init_worker) as parallel:
        iterator = parallel(delayed(run_unit)(t) for t in pending)
        for res in iterator:
            done += 1
            if res.get("converged") is False:
                converged_false += 1
            if done % 20 == 0 or done == len(pending):
                rate = done / max(time.time() - t0, 1e-9)
                eta = (len(pending) - done) / max(rate, 1e-9)
                atomic_json(PROGRESS, {
                    "total_units": len(tasks), "pending_initial": len(pending),
                    "completed_this_run": done, "remaining": len(pending) - done,
                    "units_per_sec": rate, "eta_sec": eta,
                    "convergence_warnings": converged_false,
                    "elapsed_sec": time.time() - t0,
                    "last_unit": f"{res['drug']} {res['unit_id']}",
                    "last_ap": res.get("ap"),
                })
                log(f"progress {done}/{len(pending)} "
                    f"({rate:.2f} units/s, ETA {eta/60:.1f} min) "
                    f"last={res['drug']}/{res['unit_id']} AP={res.get('ap')}",
                    "p0_2_3")

    atomic_json(OUT / "run_complete.json", {
        "status": "done", "total_units": len(tasks),
        "completed_this_run": done, "elapsed_sec": time.time() - t0,
        "convergence_warnings": converged_false,
    })
    log("P0-2/3 prediction units complete", "p0_2_3")


if __name__ == "__main__":
    main()
