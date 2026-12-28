#!/usr/bin/env python3
"""Paired isolate bootstrap for stool replacement versus target-only depth."""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score

from p0_common import P0_ROOT

DEFAULT_DIR = P0_ROOT / "p0_4c_depth_background_mem666_binaryfix"
SEED = 2026122706
PAIR_DEPTHS = [15_000, 30_000, 75_000, 150_000]
TOTAL_READS = 600_000


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--p04c-dir", type=Path, default=DEFAULT_DIR)
    ap.add_argument("--n-boot", type=int, default=2000)
    args = ap.parse_args()

    pred_dir = args.p04c_dir / "predictions"
    rng = np.random.default_rng(SEED)
    rows = []

    for pairs in PAIR_DEPTHS:
        bg = TOTAL_READS - 2 * pairs
        ta = pred_dir / f"target_only__pairs{pairs:06d}__bg000000.npz"
        mx = pred_dir / f"fixed_total_reads__pairs{pairs:06d}__bg{bg:06d}.npz"
        with np.load(ta, allow_pickle=True) as a, np.load(mx, allow_pickle=True) as b:
            if not np.array_equal(a["ids"], b["ids"]):
                raise ValueError(f"ID mismatch at {pairs}")
            y = a["y"].astype(int)
            for representation in ("binary", "log_count"):
                for view in ("graph", "linear"):
                    pa = a[f"prob_{representation}_{view}"].astype(float)
                    pb = b[f"prob_{representation}_{view}"].astype(float)
                    ap_a = average_precision_score(y, pa)
                    ap_b = average_precision_score(y, pb)
                    observed = ap_b - ap_a
                    boot = []
                    for _ in range(args.n_boot):
                        idx = rng.integers(0, len(y), len(y))
                        if len(np.unique(y[idx])) < 2:
                            continue
                        boot.append(
                            average_precision_score(y[idx], pb[idx])
                            - average_precision_score(y[idx], pa[idx])
                        )
                    rows.append({
                        "target_pairs": pairs,
                        "background_reads": bg,
                        "representation": representation,
                        "view": view,
                        "target_only_ap": ap_a,
                        "mixture_ap": ap_b,
                        "mixture_minus_target": observed,
                        "ci_low": float(np.quantile(boot, 0.025)),
                        "ci_high": float(np.quantile(boot, 0.975)),
                        "valid_bootstraps": len(boot),
                    })

    out = args.p04c_dir / "p0_4c_background_effect_paired.csv"
    pd.DataFrame(rows).to_csv(out, index=False)
    print(pd.DataFrame(rows).to_string(index=False))
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
