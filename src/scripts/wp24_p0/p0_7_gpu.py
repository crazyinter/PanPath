#!/usr/bin/env python3
"""GPU L-BFGS runner for P0-7 canonical merged endpoints.

Writes predictions to ``predictions_gpu/`` so the slow CPU sklearn run remains
an independent audit.  The objective matches the CPU control: L2 logistic
regression, C=1 (``0.5||w||^2`` penalty), balanced class weights, five grouped
folds solved as a batch when all folds use the same columns.
"""
from __future__ import annotations

import argparse
import json
import time
import warnings

import numpy as np
import torch
from scipy.sparse import load_npz

import p0_7_canonical_retrain as p07
from p0_common import CACHE_DIR, atomic_json, log
from p0_2_3_gpu import DEVICE, _solve_fixed_same_columns

warnings.filterwarnings("ignore")

OUT = p07.OUT
GPU_PRED_DIR = OUT / "predictions_gpu"
GPU_PRED_DIR.mkdir(parents=True, exist_ok=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--aggregate-only", action="store_true")
    args = ap.parse_args()

    gids = json.loads((CACHE_DIR / "gids.json").read_text(encoding="utf-8"))
    gid_row = {g: i for i, g in enumerate(gids)}
    endpoints = p07.load_endpoints(gid_row)
    atomic_json(OUT / "endpoint_design_gpu.json", {
        "device": str(DEVICE),
        "n_endpoints": len(endpoints),
        "endpoints": {d: {"n": len(e["y"]), "n_R": int(e["y"].sum()),
                          "n_S": int((1-e["y"]).sum())}
                      for d, e in endpoints.items()},
    })

    if not args.aggregate_only:
        log(f"P0-7 GPU start endpoints={len(endpoints)} device={DEVICE}", "p0_7_gpu")
        t_start = time.time()
        done = 0
        total = len(endpoints) * 2
        for drug, e in sorted(endpoints.items()):
            for rep, cache_file in [("graph", "graph_presence.npz"),
                                    ("linear", "linear_presence.npz")]:
                path = GPU_PRED_DIR / f"{p07.safe_name(drug)}__{rep}.npz"
                if path.exists():
                    try:
                        old = np.load(path, allow_pickle=True)
                        if len(old["oof"]) == len(e["y"]):
                            done += 1
                            continue
                    except Exception:
                        pass

                t0 = time.time()
                Xsp = load_npz(CACHE_DIR / cache_file).tocsr()
                Xd = torch.from_numpy(
                    Xsp[e["rows"]].toarray().astype(np.float32)
                ).to(DEVICE)
                fold_ids = sorted(np.unique(e["fold"]).tolist())
                oof, n_iter, converged, ncol = _solve_fixed_same_columns(
                    Xd, e["y"], e["fold"], fold_ids
                )
                del Xd
                if DEVICE.type == "cuda":
                    torch.cuda.empty_cache()
                from sklearn.metrics import average_precision_score
                ap_score = float(average_precision_score(e["y"], oof))
                tmp = path.with_suffix(".tmp.npz")
                np.savez_compressed(
                    tmp, drug=drug, representation=rep, y=e["y"], fold=e["fold"],
                    rows=e["rows"], oof=oof, ap=ap_score, n_iter_max=n_iter,
                    converged=converged, n_columns=ncol,
                    elapsed_sec=time.time() - t0,
                    solver="torch_lbfgs", torch_version=torch.__version__,
                )
                tmp.replace(path)
                done += 1
                log(f"P0-7 GPU {done}/{total} {drug} {rep} AP={ap_score:.6f} "
                    f"iter={n_iter} sec={time.time()-t0:.1f}", "p0_7_gpu")

        atomic_json(OUT / "gpu_run_complete.json", {
            "status": "done", "units": total,
            "elapsed_sec": time.time() - t_start, "device": str(DEVICE),
        })

    # Reuse CPU aggregation logic, but point it at GPU checkpoints.
    p07.PRED_DIR = GPU_PRED_DIR
    p07.aggregate(endpoints)
    summary_path = OUT / "p0_7_summary.json"
    gpu_summary = OUT / "p0_7_gpu_summary.json"
    if summary_path.exists():
        summary_path.replace(gpu_summary)
    csv_path = OUT / "p0_7_canonical_metrics.csv"
    gpu_csv = OUT / "p0_7_gpu_metrics.csv"
    if csv_path.exists():
        csv_path.replace(gpu_csv)
    details = OUT / "p0_7_details.json"
    if details.exists():
        details.replace(OUT / "p0_7_gpu_details.json")
    log(f"P0-7 GPU aggregate written: {gpu_summary}", "p0_7_gpu")


if __name__ == "__main__":
    main()
