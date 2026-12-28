#!/usr/bin/env python3
"""GPU runner for P0-10 shell/cloud conditional predictive gains."""
from __future__ import annotations

import json
import time
import warnings

import numpy as np
import torch
from scipy.sparse import load_npz
from sklearn.metrics import average_precision_score

import p0_10_shell_cloud_condition as p10
from p0_common import CACHE_DIR, atomic_json, log
from p0_2_3_gpu import DEVICE, _solve_fixed_same_columns

warnings.filterwarnings("ignore")

GPU_DIR = p10.OUT / "predictions_gpu"
GPU_DIR.mkdir(parents=True, exist_ok=True)


def arm_columns(arm: str, part: np.ndarray) -> np.ndarray:
    wanted = set(arm)
    mask = np.array([str(x)[0].upper() in wanted for x in part])
    return np.flatnonzero(mask)


def main() -> None:
    drugs = p10.load_drugs()
    gids = json.loads((CACHE_DIR / "gids.json").read_text(encoding="utf-8"))
    gid_row = {g: i for i, g in enumerate(gids)}
    Xsp = load_npz(CACHE_DIR / "graph_presence.npz").tocsr()
    part = np.load(CACHE_DIR / "node_partition.npy", allow_pickle=True).astype(str)

    atomic_json(p10.OUT / "design_gpu.json", {
        "device": str(DEVICE), "arms": p10.ARMS,
        "partition_counts": {k: int((part == k).sum())
                             for k in ["persistent", "shell", "cloud"]},
        "note": "Predictive conditional increments; not causal mediation.",
    })

    total = len(drugs) * len(p10.ARMS)
    done = 0
    t0 = time.time()
    for drug, d in sorted(drugs.items()):
        y = d["y"].astype(int)
        fold = d["fold"].astype(int)
        rows = np.array([gid_row[str(g)] for g in d["gids"]], dtype=int)
        fold_ids = sorted(np.unique(fold).tolist())
        for arm in p10.ARMS:
            done += 1
            path = GPU_DIR / f"{p10.safe(drug)}__{arm}.npz"
            if path.exists():
                try:
                    old = np.load(path, allow_pickle=True)
                    if len(old["oof"]) == len(y):
                        continue
                except Exception:
                    pass

            cols = arm_columns(arm, part)
            Xd = torch.from_numpy(
                Xsp[rows][:, cols].toarray().astype(np.float32)
            ).to(DEVICE)
            oof, n_iter, converged, ncol = _solve_fixed_same_columns(
                Xd, y, fold, fold_ids
            )
            del Xd
            if DEVICE.type == "cuda":
                torch.cuda.empty_cache()
            ap = float(average_precision_score(y, oof))
            tmp = path.with_suffix(".tmp.npz")
            np.savez_compressed(
                tmp, drug=drug, arm=arm, y=y, fold=fold, oof=oof, ap=ap,
                n_columns=ncol, n_iter_max=n_iter, converged=converged,
                elapsed_sec=time.time()-t0, solver="torch_lbfgs",
                torch_version=torch.__version__,
            )
            tmp.replace(path)
            if done % 10 == 0 or done == total:
                rate = done / max(time.time()-t0, 1e-9)
                eta = (total-done) / max(rate, 1e-9) / 60
                log(f"P0-10 GPU {done}/{total} {drug} {arm} AP={ap:.6f} "
                    f"ETA={eta:.1f}m", "p0_10_gpu")

    p10.PRED_DIR = GPU_DIR
    summary = p10.aggregate_results()
    for name in ["p0_10_summary.json", "p0_10_condition_gains.csv"]:
        src = p10.OUT / name
        if src.exists():
            suffix = "_gpu.json" if name.endswith(".json") else "_gpu.csv"
            dst_name = name.replace(".json", suffix).replace(".csv", suffix)
            src.replace(p10.OUT / dst_name)
    log(f"P0-10 GPU aggregate done: {summary}", "p0_10_gpu")


if __name__ == "__main__":
    main()
