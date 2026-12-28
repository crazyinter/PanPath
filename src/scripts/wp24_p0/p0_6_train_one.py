#!/usr/bin/env python3
"""Train/evaluate one P0-6 reference and write an isolated CSV shard.

This worker is intended for process-level parallelization.  Per-drug NPZ
predictions remain the resumable checkpoint; the CSV shard avoids concurrent
writes to the aggregate P0-6 tables.
"""
from __future__ import annotations

import argparse
import time

import pandas as pd

from p0_5_train_eval import cohort_gids
from p0_6_train_eval import P06, evaluate_reference


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--rid", required=True)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    started = time.strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{args.rid}] worker started at {started}", flush=True)
    gids = cohort_gids()
    metric_rows, wide_rows = evaluate_reference(args.rid, gids, force=args.force)

    out_dir = P06 / "parts"
    out_dir.mkdir(parents=True, exist_ok=True)
    metric_path = out_dir / f"{args.rid}_task_metrics_long.csv"
    wide_path = out_dir / f"{args.rid}_drug_cumulative_wide.csv"
    pd.DataFrame(metric_rows).to_csv(metric_path, index=False)
    pd.DataFrame(wide_rows).to_csv(wide_path, index=False)
    print(f"[{args.rid}] wrote {metric_path}", flush=True)
    print(f"[{args.rid}] wrote {wide_path}", flush=True)
    print(f"[{args.rid}] worker finished at {time.strftime('%Y-%m-%d %H:%M:%S')}", flush=True)


if __name__ == "__main__":
    main()
