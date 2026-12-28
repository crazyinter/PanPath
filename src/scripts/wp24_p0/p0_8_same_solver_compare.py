#!/usr/bin/env python3
"""Compare P0-8 within-fold selected models with the same CUDA solver full graph.

The P0-8 aggregate compares against frozen historical OOF predictions.  This
script uses ``gpu_graph_full`` from P0-2/P0-3 so that feature-selection and
full-matrix contrasts share the same objective, outer folds and GPU solver.
The k-curve is a fixed-grid sensitivity analysis; k is not nested-CV selected.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
from sklearn.metrics import average_precision_score

import p0_8_within_fold_selection as p08
from p0_common import P0_ROOT, atomic_json

P02_GPU = (P0_ROOT / "p0_2_3_dimension_prevalence" /
           "predictions_gpu" / "old33")
OUT = p08.OUT
P08_GPU = OUT / "predictions_gpu"
SEED = 20261227
N_BOOT = 2000


def safe(s: str) -> str:
    return p08.safe(s)


def main() -> None:
    frozen = p08.load_frozen()
    rows = []
    by_k = {k: [] for k in p08.KS}
    full_aps = []

    for di, (drug, f) in enumerate(sorted(frozen.items())):
        full_path = P02_GPU / f"{safe(drug)}__gpu_graph_full.npz"
        if not full_path.exists():
            # P0-2 file names predate some canonical spelling normalization.
            candidates = list(P02_GPU.glob(f"*{safe(drug).split('_')[0]}*__gpu_graph_full.npz"))
            if len(candidates) == 1:
                full_path = candidates[0]
            else:
                raise FileNotFoundError(f"{drug}: {full_path}; candidates={candidates[:3]}")
        zf = np.load(full_path, allow_pickle=True)
        y = f["y"]
        if len(zf["y"]) != len(y) or not np.array_equal(zf["y"].astype(int), y):
            raise ValueError(f"Label mismatch for {drug}")
        full_oof = zf["oof"].astype(float)
        full_ap = float(average_precision_score(y, full_oof))
        full_aps.append(full_ap)
        row = {"drug": drug, "n": len(y), "same_solver_full_graph_ap": full_ap}

        for k in p08.KS:
            zp = np.load(P08_GPU / f"{safe(drug)}__k{k}.npz", allow_pickle=True)
            if not np.array_equal(zp["y"].astype(int), y):
                raise ValueError(f"P0-8 label mismatch {drug} k={k}")
            oof = zp["oof"].astype(float)
            ap = float(average_precision_score(y, oof))
            delta = ap - full_ap
            row[f"k{k}_ap"] = ap
            row[f"k{k}_delta"] = delta
            by_k[k].append(delta)
        rows.append(row)

    csv_path = OUT / "p0_8_same_solver_comparison.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    rng = np.random.default_rng(SEED)
    summary = {
        "status": "done",
        "comparator": "P0-2/P0-3 gpu_graph_full, same balanced L2 logistic objective and outer folds",
        "n_drugs": len(rows),
        "macro_full_graph_ap": float(np.mean(full_aps)),
        "selection_note": "ANOVA F selection used outer-training labels only; fixed k grid is not nested-CV tuning.",
        "ks": {},
    }
    for k, vals in by_k.items():
        arr = np.asarray(vals, dtype=float)
        boots = np.array([
            rng.choice(arr, len(arr), replace=True).mean()
            for _ in range(N_BOOT)
        ])
        selected_aps = np.array([r[f"k{k}_ap"] for r in rows])
        summary["ks"][str(k)] = {
            "macro_selected_ap": float(selected_aps.mean()),
            "mean_delta_vs_same_solver_full": float(arr.mean()),
            "drug_boot_ci95": [float(np.percentile(boots, 2.5)),
                               float(np.percentile(boots, 97.5))],
            "n_positive": int((arr > 0).sum()),
        }

    atomic_json(OUT / "p0_8_same_solver_comparison.json", summary)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
