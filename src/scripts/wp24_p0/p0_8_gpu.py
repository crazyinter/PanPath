#!/usr/bin/env python3
"""GPU runner for leakage-free within-fold ANOVA selection (P0-8)."""
from __future__ import annotations

import time
import warnings

import numpy as np
import torch
from scipy.sparse import load_npz
from sklearn.feature_selection import f_classif
from sklearn.metrics import average_precision_score

import p0_8_within_fold_selection as p08
from p0_common import CACHE_DIR, atomic_json, log
from p0_2_3_gpu import DEVICE, _fit_predict_one

warnings.filterwarnings("ignore")

GPU_DIR = p08.OUT / "predictions_gpu"
GPU_DIR.mkdir(parents=True, exist_ok=True)
_X = None
_GID_ROW = None


def init() -> None:
    global _X, _GID_ROW
    if _X is None:
        _X = load_npz(CACHE_DIR / "graph_presence.npz").tocsr()
        import json
        gids = json.loads((CACHE_DIR / "gids.json").read_text(encoding="utf-8"))
        _GID_ROW = {g: i for i, g in enumerate(gids)}


def run(drug: str, k: int, gids: np.ndarray, y: np.ndarray, fold: np.ndarray) -> dict:
    path = GPU_DIR / f"{p08.safe(drug)}__k{k}.npz"
    if path.exists():
        d = np.load(path, allow_pickle=True)
        if len(d["oof"]) == len(y):
            return {"drug": drug, "k": k, "ap": float(d["ap"]), "status": "skipped"}

    init()
    t0 = time.time()
    rows = np.array([_GID_ROW[str(g)] for g in gids], dtype=int)
    oof = np.zeros(len(y), dtype=float)
    selected_counts = []
    iters = []
    for fk in sorted(np.unique(fold)):
        tr, te = fold != fk, fold == fk
        Xtr_sp = _X[rows[tr]]
        scores, _ = f_classif(Xtr_sp, y[tr])
        scores = np.nan_to_num(scores, nan=-np.inf,
                               posinf=np.finfo(float).max, neginf=-np.inf)
        cols = np.argsort(-scores, kind="stable")[:min(k, Xtr_sp.shape[1])]
        selected_counts.append(len(cols))
        Xtr = Xtr_sp[:, cols].toarray().astype(np.float32)
        Xte = _X[rows[te]][:, cols].toarray().astype(np.float32)
        pred, n_iter, converged = _fit_predict_one(Xtr, y[tr], Xte)
        oof[te] = pred
        iters.append(n_iter)
    ap = float(average_precision_score(y, oof))
    tmp = path.with_suffix(".tmp.npz")
    np.savez_compressed(tmp, drug=drug, k=k, y=y, fold=fold, oof=oof, ap=ap,
                        selected_counts=np.array(selected_counts),
                        n_iter_max=max(iters), elapsed_sec=time.time()-t0,
                        solver="torch_lbfgs", torch_version=torch.__version__)
    tmp.replace(path)
    if DEVICE.type == "cuda":
        torch.cuda.empty_cache()
    return {"drug": drug, "k": k, "ap": ap, "elapsed": time.time()-t0}


def main() -> None:
    frozen = p08.load_frozen()
    jobs = p08.build_jobs(frozen)
    atomic_json(p08.OUT / "design_gpu.json", {
        "device": str(DEVICE), "n_drugs": len(frozen), "ks": p08.KS,
        "selection": "training-fold ANOVA F only", "seed": p08.SEED,
    })
    log(f"P0-8 GPU start jobs={len(jobs)} device={DEVICE}", "p0_8_gpu")
    t0 = time.time()
    for i, job in enumerate(jobs, 1):
        res = run(*job)
        if i % 10 == 0 or i == len(jobs):
            rate = i / max(time.time()-t0, 1e-9)
            eta = (len(jobs)-i) / max(rate, 1e-9) / 60
            log(f"P0-8 GPU {i}/{len(jobs)} {res['drug']} k={res['k']} "
                f"AP={res['ap']:.6f} ETA={eta:.1f}m", "p0_8_gpu")

    p08.PRED_DIR = GPU_DIR
    summary = p08.aggregate_results()
    for name in ["p0_8_summary.json", "p0_8_within_fold_selection.csv"]:
        src = p08.OUT / name
        if src.exists():
            dst = p08.OUT / name.replace(".json", "_gpu.json").replace(".csv", "_gpu.csv")
            src.replace(dst)
    log(f"P0-8 GPU aggregate done: {summary}", "p0_8_gpu")


if __name__ == "__main__":
    main()
