#!/usr/bin/env python3
"""CUDA LBFGS runner for P0-2/P0-3 controls.

The reference CPU implementation is ``p0_2_3_model_controls.py`` and remains
the exact sklearn solver path.  This runner writes to a separate
``predictions_gpu/`` directory so a full high-dimensional grid can be completed
on the RTX 4090 without mixing partially completed CPU and GPU outputs.

Objective for every fold (C=1, balanced class weights, unpenalized intercept):

    0.5 * ||coef||_2^2 + sum_i sample_weight_i * logistic_loss_i

For masks whose selected columns are identical across folds, the five folds
are solved as a small batched GEMM problem.  Training-derived prevalence masks
use different columns per fold and therefore run one fold at a time.

Each completed drug/rule/seed is atomically saved as an NPZ; reruns skip it.
"""
from __future__ import annotations

import argparse
import json
import time
import warnings

import numpy as np
import torch
from sklearn.metrics import average_precision_score

from p0_common import CACHE_DIR, OOF_DIR, P0_ROOT, atomic_json, log
import p0_2_3_model_controls as cpu

warnings.filterwarnings("ignore")

OUT = P0_ROOT / "p0_2_3_dimension_prevalence"
PRED_DIR = OUT / "predictions_gpu"
PROGRESS = OUT / "progress_gpu.json"
PRED_DIR.mkdir(parents=True, exist_ok=True)

# Reuse all deterministic masks/task definitions, but isolate GPU checkpoints.
cpu.PRED_DIR = PRED_DIR
DEVICE = torch.device("cuda" if torch.cuda.is_available() else "cpu")
DTYPE = torch.float32
MAX_ITER = 2000


def _class_weights(y: torch.Tensor, train_mask: torch.Tensor) -> torch.Tensor:
    n = y.shape[0]
    w = torch.zeros(n, device=y.device, dtype=DTYPE)
    for label in (0, 1):
        m = train_mask & (y == label)
        count = int(m.sum().item())
        if count:
            w[m] = n / (2.0 * count)
    return w


def _solve_batched(X: torch.Tensor, y: np.ndarray, fold: np.ndarray,
                   fold_ids: list[int], row_mask_by_fold: list[np.ndarray] | None = None,
                   cols_by_fold: list[np.ndarray] | None = None):
    """Solve B folds.

    Fixed-column case: X is n x k and training rows are zero-weighted.
    Variable-column case: cols_by_fold is supplied and each fold has its own
    dense matrix; B is effectively one per call.
    """
    if cols_by_fold is None:
        return _solve_fixed_same_columns(X, y, fold, fold_ids)
    oof = np.zeros(len(y), dtype=np.float64)
    iters = []
    for fk, cols in zip(fold_ids, cols_by_fold):
        tr = fold != fk
        te = fold == fk
        Xtr = X[np.ix_(tr, cols)]
        Xte = X[np.ix_(te, cols)]
        p, n_iter, converged = _fit_predict_one(Xtr, y[tr], Xte)
        oof[te] = p
        iters.append(n_iter)
    return oof, max(iters), all(i < MAX_ITER for i in iters), len(cols_by_fold[0])


def _fit_predict_one(Xtr_np: np.ndarray, ytr: np.ndarray,
                     Xte_np: np.ndarray):
    Xtr = torch.from_numpy(np.ascontiguousarray(Xtr_np, dtype=np.float32)).to(DEVICE)
    Xte = torch.from_numpy(np.ascontiguousarray(Xte_np, dtype=np.float32)).to(DEVICE)
    yt = torch.from_numpy(ytr.astype(np.float32)).to(DEVICE)
    n = Xtr.shape[0]
    n0 = max(int((yt == 0).sum().item()), 1)
    n1 = max(int((yt == 1).sum().item()), 1)
    w = torch.where(yt == 1, n / (2 * n1), n / (2 * n0))

    coef = torch.zeros(Xtr.shape[1], device=DEVICE, dtype=DTYPE, requires_grad=True)
    intercept = torch.zeros(1, device=DEVICE, dtype=DTYPE, requires_grad=True)
    opt = torch.optim.LBFGS(
        [coef, intercept], lr=1.0, max_iter=MAX_ITER, history_size=50,
        line_search_fn="strong_wolfe", tolerance_grad=1e-7,
        tolerance_change=1e-9,
    )

    def closure():
        opt.zero_grad(set_to_none=True)
        logits = Xtr @ coef + intercept
        bce = torch.nn.functional.binary_cross_entropy_with_logits(
            logits, yt, reduction="none")
        loss = 0.5 * coef.pow(2).sum() + (w * bce).sum()
        loss.backward()
        return loss

    opt.step(closure)
    n_iter = int(opt.state[coef].get("n_iter", MAX_ITER))
    with torch.no_grad():
        p = torch.sigmoid(Xte @ coef + intercept).detach().cpu().numpy()
    finite = bool(torch.isfinite(coef).all().item() and torch.isfinite(intercept).all().item())
    return p, n_iter, finite and n_iter < MAX_ITER


def _solve_fixed_same_columns(X: torch.Tensor, y: np.ndarray, fold: np.ndarray,
                              fold_ids: list[int]):
    n, k = X.shape
    b = len(fold_ids)
    yt = torch.from_numpy(y.astype(np.float32)).to(DEVICE)
    foldt = torch.from_numpy(fold.astype(np.int64)).to(DEVICE)
    train_masks = torch.stack([foldt != fk for fk in fold_ids])
    weights = torch.stack([_class_weights(yt, m) for m in train_masks])

    coef = torch.zeros(b, k, device=DEVICE, dtype=DTYPE, requires_grad=True)
    intercept = torch.zeros(b, device=DEVICE, dtype=DTYPE, requires_grad=True)
    opt = torch.optim.LBFGS(
        [coef, intercept], lr=1.0, max_iter=MAX_ITER, history_size=50,
        line_search_fn="strong_wolfe", tolerance_grad=1e-7,
        tolerance_change=1e-9,
    )
    y_expand = yt[None, :].expand(b, n)

    def closure():
        opt.zero_grad(set_to_none=True)
        # X: n x k; coef: b x k -> logits: b x n
        logits = torch.einsum("nk,bk->bn", X, coef) + intercept[:, None]
        bce = torch.nn.functional.binary_cross_entropy_with_logits(
            logits, y_expand, reduction="none")
        loss = 0.5 * coef.pow(2).sum() + (weights * bce).sum()
        loss.backward()
        return loss

    opt.step(closure)
    n_iters = [int(opt.state[coef].get("n_iter", MAX_ITER))] * b
    finite = bool(torch.isfinite(coef).all().item() and torch.isfinite(intercept).all().item())

    oof = np.zeros(n, dtype=np.float64)
    with torch.no_grad():
        probs = torch.sigmoid(
            torch.einsum("nk,bk->bn", X, coef) + intercept[:, None]
        ).detach().cpu().numpy()
    for bi, fk in enumerate(fold_ids):
        te = fold == fk
        oof[te] = probs[bi, te]
    return oof, max(n_iters), finite and max(n_iters) < MAX_ITER, k


def fit_task(task: dict) -> dict:
    Xsp = cpu._XG if task["feature"] == "graph" else cpu._XL
    rows = task["rows"]
    y = task["y"]
    fold = task["fold"]
    fold_ids = sorted(np.unique(fold).tolist())
    rule = task["rule"]
    k = task.get("k")
    fixed_cols = task.get("fixed_cols")

    if rule == "train_prevalence":
        # Columns are fold-specific and selected using training rows only.
        cols_by_fold = []
        for fk in fold_ids:
            tr = fold != fk
            cols_by_fold.append(cpu.topk_mean(Xsp[rows[tr]], k))
        # Fold-specific matrices are handled one fold at a time because their
        # selected coordinate sets differ.
        oof = np.zeros(len(y), dtype=np.float64)
        iters = []
        for fk, cols in zip(fold_ids, cols_by_fold):
            tr, te = fold != fk, fold == fk
            Xtr = Xsp[rows[tr]][:, cols].toarray().astype(np.float32)
            Xte = Xsp[rows[te]][:, cols].toarray().astype(np.float32)
            p, ni, conv = _fit_predict_one(Xtr, y[tr], Xte)
            oof[te] = p
            iters.append(ni)
        n_columns = int(k)
        n_iter_max = max(iters)
        converged = n_iter_max < MAX_ITER
    else:
        if fixed_cols is not None:
            cols = np.asarray(fixed_cols, dtype=int)
        else:
            cols = np.arange(Xsp.shape[1], dtype=int)
        Xd = torch.from_numpy(
            Xsp[rows][:, cols].toarray().astype(np.float32)
        ).to(DEVICE)
        oof, n_iter_max, converged, n_columns = _solve_fixed_same_columns(
            Xd, y, fold, fold_ids)
        del Xd
        if DEVICE.type == "cuda":
            torch.cuda.empty_cache()

    ap = float(average_precision_score(y, oof))
    return {
        "ap": ap,
        "oof": oof,
        "n_columns": int(n_columns),
        "converged": bool(converged),
        "n_iter_max": int(n_iter_max),
    }


def gpu_full_tasks(gid_row: dict[str, int]) -> list[dict]:
    """Matched GPU full-dimensional baselines, in addition to frozen sklearn."""
    tasks = []
    for npz in sorted(OOF_DIR.glob("*.npz")):
        d = np.load(npz, allow_pickle=True)
        drug = str(d["antibiotic"])
        rows = np.array([gid_row[str(g)] for g in d["gids"]], dtype=int)
        common = {
            "prefix": "old33", "drug": drug, "rows": rows,
            "y": d["y"].astype(int), "fold": d["fold"].astype(int),
        }
        for feature in ("graph", "linear"):
            tasks.append({
                **common, "unit_id": f"gpu_{feature}_full",
                "feature": feature, "rule": "full", "k": None,
                "fixed_cols": None,
            })
    return tasks


def build_tasks():
    cpu._init_worker()
    gids = json.loads((CACHE_DIR / "gids.json").read_text(encoding="utf-8"))
    gid_row = {g: i for i, g in enumerate(gids)}
    st_map = cpu.load_st_map() if hasattr(cpu, "load_st_map") else None
    # p0_common.load_st_map is imported into cpu namespace.
    st_map = cpu.load_st_map()
    cpu.copy_frozen_units()
    tasks = cpu.old_tasks(gid_row) + gpu_full_tasks(gid_row)
    tasks += cpu.canonical_tasks(gids, gid_row, st_map)
    return tasks


def validate_against_cpu(limit: int = 5) -> None:
    tasks = build_tasks()
    checked = 0
    print(f"device={DEVICE}; validating GPU against completed CPU NPZs")
    cpu_pred_dir = OUT / "predictions"
    for t in tasks:
        cpu_path = (
            cpu_pred_dir / cpu.safe_name(t["prefix"]) /
            f"{cpu.safe_name(t['drug'])}__{cpu.safe_name(t['unit_id'])}.npz"
        )
        if not cpu_path.exists() or t["rule"] == "train_prevalence":
            continue
        d = np.load(cpu_path, allow_pickle=True)
        if "oof" not in d:
            continue
        res = fit_task(t)
        cpu_ap = float(d["ap"])
        gpu_ap = res["ap"]
        corr = float(np.corrcoef(d["oof"], res["oof"])[0, 1])
        mad = float(np.mean(np.abs(d["oof"] - res["oof"])))
        print(f"{t['drug'][:32]:32s} {t['unit_id'][:34]:34s} "
              f"CPU={cpu_ap:.6f} GPU={gpu_ap:.6f} d={gpu_ap-cpu_ap:+.6f} "
              f"corr={corr:.6f} MAD={mad:.5f} iter={res['n_iter_max']}")
        checked += 1
        if checked >= limit:
            break
    if checked == 0:
        print("no suitable completed fixed-column CPU units found")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--validate", type=int, default=0,
                    help="Compare this many existing CPU units, then exit.")
    args = ap.parse_args()

    if args.validate:
        validate_against_cpu(args.validate)
        return

    tasks = build_tasks()
    pending = []
    for t in tasks:
        p = cpu.unit_path(t["prefix"], t["drug"], t["unit_id"])
        if not p.exists():
            pending.append(t)
    if args.limit:
        pending = pending[:args.limit]

    atomic_json(PROGRESS, {
        "device": str(DEVICE),
        "total_units": len(tasks),
        "existing": len(tasks) - len(pending),
        "pending": len(pending),
        "started_at": time.strftime("%Y-%m-%d %H:%M:%S"),
    })
    log(f"GPU P0-2/3 start total={len(tasks)} pending={len(pending)} device={DEVICE}",
        "p0_2_3_gpu")

    t0 = time.time()
    done = 0
    failures = []
    for t in pending:
        path = cpu.unit_path(t["prefix"], t["drug"], t["unit_id"])
        unit_t0 = time.time()
        try:
            res = fit_task(t)
            tmp = path.with_suffix(".tmp.npz")
            np.savez_compressed(
                tmp,
                drug=t["drug"], unit_id=t["unit_id"], y=t["y"], fold=t["fold"],
                rows=t["rows"], oof=res["oof"], ap=res["ap"],
                n_columns=res["n_columns"], converged=res["converged"],
                n_iter_max=res["n_iter_max"], elapsed_sec=time.time() - unit_t0,
                solver="torch_cuda_lbfgs", torch_version=torch.__version__,
            )
            tmp.replace(path)
            done += 1
            if done % 5 == 0 or done == len(pending):
                rate = done / max(time.time() - t0, 1e-9)
                eta = (len(pending) - done) / max(rate, 1e-9)
                atomic_json(PROGRESS, {
                    "device": str(DEVICE), "total_units": len(tasks),
                    "completed_this_run": done, "remaining": len(pending) - done,
                    "units_per_sec": rate, "eta_sec": eta,
                    "elapsed_sec": time.time() - t0,
                    "last_unit": f"{t['drug']} {t['unit_id']}",
                    "last_ap": res["ap"],
                })
                log(f"GPU progress {done}/{len(pending)} ({rate:.3f}/s, "
                    f"ETA {eta/60:.1f} min) last={t['drug']}/"
                    f"{t['unit_id']} AP={res['ap']:.6f} "
                    f"iter={res['n_iter_max']} sec={time.time()-unit_t0:.1f}",
                    "p0_2_3_gpu")
        except Exception as exc:
            failures.append({"drug": t["drug"], "unit": t["unit_id"],
                             "error": repr(exc)})
            log(f"FAIL {t['drug']}/{t['unit_id']}: {exc!r}", "p0_2_3_gpu")
            atomic_json(OUT / "gpu_failures.json", failures)
            raise

    atomic_json(OUT / "gpu_run_complete.json", {
        "status": "done", "total_units": len(tasks),
        "completed_this_run": done, "elapsed_sec": time.time() - t0,
        "failures": failures,
    })
    log(f"GPU P0-2/3 complete: {done} units in {(time.time()-t0)/60:.1f} min",
        "p0_2_3_gpu")


if __name__ == "__main__":
    main()
