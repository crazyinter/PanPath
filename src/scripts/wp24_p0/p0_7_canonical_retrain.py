#!/usr/bin/env python3
"""P0-7: retrain canonical synonym-merged phenotype endpoints.

The P0-1 audit quantified name normalization and conflicts but did not refit
models after merging spellings.  This script performs that sensitivity run for
canonical endpoints with at least 100 isolates in each class.  Folds are
lineage-grouped and deterministic; because merging changes the sample set,
these folds are not claimed to be identical to the frozen legacy 33-column
folds.

Resumability: one compressed NPZ is written per drug x representation.
Aggregation reads completed predictions and can be rerun independently.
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
from joblib import Parallel, delayed
from scipy.sparse import load_npz
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score
from sklearn.model_selection import StratifiedGroupKFold

from p0_common import CACHE_DIR, P0_ROOT, atomic_json, groups_for, load_st_map, log

OUT = P0_ROOT / "p0_7_canonical_retrain"
PRED_DIR = OUT / "predictions"
OUT.mkdir(parents=True, exist_ok=True)
PRED_DIR.mkdir(parents=True, exist_ok=True)

PAIR_CSV = P0_ROOT / "p0_1_endpoints" / "canonical_clean_pairs_strict.csv"
SUMMARY_CSV = P0_ROOT / "p0_1_endpoints" / "canonical_endpoint_summary_strict.csv"
SEED = 20261227
N_BOOT = 1000

_XG = None
_XL = None


def _init_worker() -> None:
    global _XG, _XL
    _XG = load_npz(CACHE_DIR / "graph_presence.npz").tocsr()
    _XL = load_npz(CACHE_DIR / "linear_presence.npz").tocsr()


def safe_name(s: str) -> str:
    return "".join(ch if ch.isalnum() or ch in "._-=" else "_" for ch in str(s))


def load_endpoints(gid_row: dict[str, int]) -> dict[str, dict]:
    selected: set[str] = set()
    if SUMMARY_CSV.exists():
        with SUMMARY_CSV.open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                flag = str(r.get("selected_r100_s100", "")).strip()
                if flag in {"1", "True", "true"}:
                    selected.add(r["drug"])

    buckets: dict[str, dict[str, int]] = {}
    with PAIR_CSV.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            drug = r["canonical_drug"]
            gid = r["genome_id"]
            if not drug or gid not in gid_row:
                continue
            if selected and drug not in selected:
                continue
            y = 1 if r["label"] == "R" else 0
            b = buckets.setdefault(drug, {})
            # Strict pairs are already deduplicated; guard anyway.
            if gid in b and b[gid] != y:
                raise ValueError(f"duplicate conflicting strict pair: {drug} {gid}")
            b[gid] = y

    endpoints: dict[str, dict] = {}
    st_map = load_st_map()
    for drug, mapping in buckets.items():
        gids = sorted(mapping)
        y = np.array([mapping[g] for g in gids], dtype=int)
        if y.sum() < 100 or (1 - y).sum() < 100:
            continue
        rows = np.array([gid_row[g] for g in gids], dtype=int)
        groups = groups_for(gids, st_map)
        fold = np.zeros(len(y), dtype=int)
        splitter = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=20261218)
        for fk, (_tr, te) in enumerate(splitter.split(rows, y, groups)):
            fold[te] = fk
        endpoints[drug] = {"gids": gids, "rows": rows, "y": y, "fold": fold, "groups": groups}
    return endpoints


def fit_unit(drug: str, rep: str, rows: np.ndarray, y: np.ndarray, fold: np.ndarray) -> dict:
    path = PRED_DIR / f"{safe_name(drug)}__{rep}.npz"
    if path.exists():
        try:
            d = np.load(path, allow_pickle=True)
            if "oof" in d and "ap" in d and len(d["oof"]) == len(y):
                return {"status": "skipped", "drug": drug, "rep": rep, "ap": float(d["ap"])}
        except Exception:
            pass

    t0 = time.time()
    X = _XG if rep == "graph" else _XL
    oof = np.zeros(len(y), dtype=np.float64)
    iters = []
    for fk in sorted(np.unique(fold)):
        tr, te = fold != fk, fold == fk
        clf = LogisticRegression(
            C=1.0,
            solver="lbfgs",
            class_weight="balanced",
            max_iter=2000,
            random_state=20261218,
        )
        clf.fit(X[rows[tr]], y[tr])
        oof[te] = clf.predict_proba(X[rows[te]])[:, 1]
        iters.append(int(np.max(clf.n_iter_)))
    ap = float(average_precision_score(y, oof))
    tmp = path.with_suffix(".tmp.npz")
    np.savez_compressed(
        tmp,
        drug=drug,
        representation=rep,
        gids=np.array([]),  # filled by caller-independent aggregation from task JSON sidecar
        rows=rows,
        y=y,
        fold=fold,
        oof=oof,
        ap=ap,
        n_iter_max=max(iters),
        elapsed_sec=time.time() - t0,
    )
    tmp.replace(path)
    return {"status": "done", "drug": drug, "rep": rep, "ap": ap,
            "elapsed_sec": time.time() - t0, "n_iter_max": max(iters)}


def stratified_boot_delta(y: np.ndarray, pg: np.ndarray, pl: np.ndarray,
                          seed: int) -> tuple[float, float]:
    rng = np.random.default_rng(seed)
    idx1 = np.flatnonzero(y == 1)
    idx0 = np.flatnonzero(y == 0)
    vals = []
    for _ in range(N_BOOT):
        idx = np.concatenate([
            rng.choice(idx1, len(idx1), replace=True),
            rng.choice(idx0, len(idx0), replace=True),
        ])
        vals.append(average_precision_score(y[idx], pg[idx]) -
                    average_precision_score(y[idx], pl[idx]))
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return float(lo), float(hi)


def st_boot_delta(y: np.ndarray, pg: np.ndarray, pl: np.ndarray,
                  groups: np.ndarray, seed: int) -> tuple[float, float, int]:
    rng = np.random.default_rng(seed)
    uniq = np.unique(groups)
    by = {g: np.flatnonzero(groups == g) for g in uniq}
    vals = []
    for _ in range(N_BOOT):
        chosen = rng.choice(uniq, len(uniq), replace=True)
        idx = np.concatenate([by[g] for g in chosen])
        if len(np.unique(y[idx])) < 2:
            continue
        vals.append(average_precision_score(y[idx], pg[idx]) -
                    average_precision_score(y[idx], pl[idx]))
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return float(lo), float(hi), len(uniq)


def aggregate(endpoints: dict[str, dict]) -> None:
    rows_out = []
    details = {}
    deltas = []
    for drug, e in sorted(endpoints.items()):
        gp = PRED_DIR / f"{safe_name(drug)}__graph.npz"
        lp = PRED_DIR / f"{safe_name(drug)}__linear.npz"
        if not (gp.exists() and lp.exists()):
            continue
        dg = np.load(gp, allow_pickle=True)
        dl = np.load(lp, allow_pickle=True)
        y = dg["y"].astype(int)
        pg, pl = dg["oof"].astype(float), dl["oof"].astype(float)
        ag, al = float(dg["ap"]), float(dl["ap"])
        delta = ag - al
        ci = stratified_boot_delta(y, pg, pl, SEED + len(deltas))
        stci = st_boot_delta(y, pg, pl, e["groups"], SEED + 10000 + len(deltas))
        rows_out.append({
            "drug": drug, "n": len(y), "n_R": int(y.sum()), "n_S": int((1-y).sum()),
            "n_st_groups": stci[2], "graph_ap": ag, "linear_ap": al,
            "delta_ap": delta, "stratified_boot_low": ci[0], "stratified_boot_high": ci[1],
            "st_boot_low": stci[0], "st_boot_high": stci[1],
            "graph_n_iter_max": int(dg["n_iter_max"]),
            "linear_n_iter_max": int(dl["n_iter_max"]),
        })
        details[drug] = {"gids": e["gids"], **{k: v.tolist() if isinstance(v, np.ndarray) else v
                                               for k, v in e.items() if k != "gids"}}
        deltas.append(delta)

    if not rows_out:
        return
    csv_path = OUT / "p0_7_canonical_metrics.csv"
    fields = list(rows_out[0].keys())
    tmp = csv_path.with_suffix(".csv.tmp")
    with tmp.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader(); w.writerows(rows_out)
    tmp.replace(csv_path)

    arr = np.array(deltas)
    rng = np.random.default_rng(SEED + 999)
    macro_boot = []
    for _ in range(2000):
        macro_boot.append(rng.choice(arr, len(arr), replace=True).mean())
    summary = {
        "status": "done",
        "n_endpoints": len(arr),
        "macro_graph_ap": float(np.mean([r["graph_ap"] for r in rows_out])),
        "macro_linear_ap": float(np.mean([r["linear_ap"] for r in rows_out])),
        "macro_delta": float(arr.mean()),
        "macro_drug_boot_ci95": [float(np.percentile(macro_boot, 2.5)),
                                  float(np.percentile(macro_boot, 97.5))],
        "n_positive": int((arr > 0).sum()),
        "note": "Canonical merged labels and regenerated lineage-grouped folds; not identical sample/fold denominator to frozen legacy 33 endpoints.",
        "seed": SEED,
        "n_boot_per_drug": N_BOOT,
    }
    atomic_json(OUT / "p0_7_summary.json", summary)
    atomic_json(OUT / "p0_7_details.json", details)
    log(f"P0-7 aggregate {len(arr)} endpoints, macro delta={arr.mean():.6f}", "p0_7")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--aggregate-only", action="store_true")
    args = ap.parse_args()

    gids = json.loads((CACHE_DIR / "gids.json").read_text(encoding="utf-8"))
    gid_row = {g: i for i, g in enumerate(gids)}
    endpoints = load_endpoints(gid_row)
    atomic_json(OUT / "endpoint_design.json", {
        "n_endpoints": len(endpoints),
        "endpoints": {d: {"n": len(e["y"]), "n_R": int(e["y"].sum()),
                          "n_S": int((1-e["y"]).sum()),
                          "n_st_groups": int(len(np.unique(e["groups"])))}
                      for d, e in endpoints.items()},
    })
    log(f"P0-7 endpoints={len(endpoints)}", "p0_7")

    if not args.aggregate_only:
        jobs = []
        for drug, e in endpoints.items():
            for rep in ("graph", "linear"):
                jobs.append((drug, rep, e["rows"], e["y"], e["fold"]))
        _init_worker()
        done = 0
        with Parallel(n_jobs=args.workers, initializer=_init_worker) as parallel:
            for res in parallel(delayed(fit_unit)(*j) for j in jobs):
                done += 1
                if done % 10 == 0 or done == len(jobs):
                    log(f"fit {done}/{len(jobs)} {res['drug']} {res['rep']} AP={res.get('ap')}", "p0_7")
        atomic_json(OUT / "fit_complete.json", {"status": "done", "units": len(jobs)})

    aggregate(endpoints)


if __name__ == "__main__":
    main()
