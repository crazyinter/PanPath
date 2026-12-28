#!/usr/bin/env python3
"""ST-block bootstrap for every P0-4c depth/background scenario."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from p0_common import P0_ROOT
from p0_4_st_cluster_bootstrap import evaluate_scope, load_st_map

ST_MAP = (
    P0_ROOT.parents[2]
    / "data" / "06_external" / "liverpool" / "st_mlst" / "liverpool_st_map.csv"
)
DEFAULT_DIR = P0_ROOT / "p0_4c_depth_background_mem666_binaryfix"
SEED = 2026122705


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--p04c-dir", type=Path, default=DEFAULT_DIR)
    ap.add_argument("--st-map", type=Path, default=ST_MAP)
    ap.add_argument("--n-boot", type=int, default=2000)
    args = ap.parse_args()

    pred_dir = args.p04c_dir / "predictions"
    paths = sorted(pred_dir.glob("*.npz"))
    if not paths:
        raise FileNotFoundError(f"No P0-4c prediction NPZs in {pred_dir}")

    st_map = load_st_map(args.st_map)
    rows = []
    details = {"seed": SEED, "n_boot": args.n_boot, "scenarios": {}}

    for pi, path in enumerate(paths):
        with np.load(path, allow_pickle=True) as d:
            ids = d["ids"].astype(str)
            y = d["y"].astype(int)
            scenario = json.loads(d["detail_json"].item())["scenario"]
            scenario_tag = path.stem

        details["scenarios"][scenario_tag] = {"scenario": scenario, "representations": {}}
        for ri, representation in enumerate(("binary", "log_count")):
            pg_key = f"prob_{representation}_graph"
            pl_key = f"prob_{representation}_linear"
            with np.load(path, allow_pickle=True) as d:
                pg = d[pg_key].astype(float)
                pl = d[pl_key].astype(float)

            for si, scope in enumerate(("known_st", "missing_as_singleton")):
                res, mask = evaluate_scope(
                    scope, ids, y, pg, pl, st_map, args.n_boot,
                    SEED + pi * 1009 + ri * 101 + si * 10007,
                )
                res.pop("delta_distribution", None)
                details["scenarios"][scenario_tag]["representations"] \
                    .setdefault(representation, {})[scope] = res
                rows.append({
                    "tag": scenario_tag,
                    "condition": scenario["condition"],
                    "target_pairs": scenario["target_pairs"],
                    "background_reads": scenario["background_reads"],
                    "target_read_fraction": scenario["target_read_fraction"],
                    "representation": representation,
                    "scope": scope,
                    "n": res["n"],
                    "n_pos": res["n_pos"],
                    "n_clusters": res["n_clusters"],
                    "cluster_size_median": res["cluster_size_median"],
                    "valid_bootstraps": res["valid_bootstraps"],
                    "graph_ap_mean": res["graph_ap_mean"],
                    "linear_ap_mean": res["linear_ap_mean"],
                    "delta_ap_mean": res["delta_ap_mean"],
                    "delta_ci_low": res["delta_ci95"][0],
                    "delta_ci_high": res["delta_ci95"][1],
                    "n_missing_or_excluded": res["n_missing_or_excluded"],
                })
        print(f"completed {scenario_tag}", flush=True)

    out_dir = args.p04c_dir / "st_cluster_bootstrap"
    out_dir.mkdir(parents=True, exist_ok=True)
    csv_path = out_dir / "p0_4c_st_cluster_bootstrap.csv"
    json_path = out_dir / "p0_4c_st_cluster_bootstrap.json"
    pd.DataFrame(rows).to_csv(csv_path, index=False)
    with open(json_path, "w", encoding="utf-8") as fh:
        json.dump(details, fh, ensure_ascii=False, indent=2)
    print(pd.DataFrame(rows).to_string(index=False))
    print(f"\nwrote {csv_path}")
    print(f"wrote {json_path}")


if __name__ == "__main__":
    main()
