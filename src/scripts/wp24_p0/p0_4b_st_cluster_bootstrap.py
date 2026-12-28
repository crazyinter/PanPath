#!/usr/bin/env python3
"""ST block bootstrap for P0-4b read-aware MEM predictions."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from p0_4_st_cluster_bootstrap import evaluate_scope, load_st_map

ROOT = Path(__file__).resolve().parents[3]
P04A = ROOT / "data/05_results/wp24_p0_controls/p0_4_external_panel"
P04B = ROOT / "data/05_results/wp24_p0_controls/p0_4b_read_aware"
ST_MAP = ROOT / "data/06_external/liverpool/st_mlst/liverpool_st_map.csv"
SEED = 2026122702


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--panel-dir", type=Path, default=P04A)
    ap.add_argument("--read-aware-dir", type=Path, default=P04B)
    ap.add_argument("--st-map", type=Path, default=ST_MAP)
    ap.add_argument("--n-boot", type=int, default=2000)
    args = ap.parse_args()

    st_map = load_st_map(args.st_map)
    with np.load(args.panel_dir / "external_predictions/meropenem.npz", allow_pickle=True) as d:
        label_ids = d["isolate"].astype(str)
        label_y = d["y"].astype(int)
    y_by_id = dict(zip(label_ids, label_y))

    rows = []
    details = {"seed": SEED, "n_boot": args.n_boot, "representations": {}}
    for ri, representation in enumerate(("binary", "log_count")):
        paths = {
            view: args.read_aware_dir / "predictions" / f"meropenem__{view}__{representation}.npz"
            for view in ("graph", "linear")
        }
        with np.load(paths["graph"], allow_pickle=True) as dg, \
             np.load(paths["linear"], allow_pickle=True) as dl:
            ids_g = dg["external_ids"].astype(str)
            ids_l = dl["external_ids"].astype(str)
            if not np.array_equal(ids_g, ids_l):
                raise ValueError(f"ID mismatch for {representation}")
            ids = ids_g
            pg = dg["external"].astype(float)
            pl = dl["external"].astype(float)
        y = np.asarray([y_by_id[x] for x in ids], dtype=int)

        details["representations"][representation] = {"scopes": {}}
        for si, scope in enumerate(("known_st", "missing_as_singleton")):
            res, mask = evaluate_scope(
                scope, ids, y, pg, pl, st_map, args.n_boot,
                SEED + ri * 101 + si * 10007,
            )
            res.pop("delta_distribution", None)
            res["matched_isolates"] = ids[mask].tolist()
            details["representations"][representation]["scopes"][scope] = res
            rows.append({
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

    out_dir = args.read_aware_dir / "st_cluster_bootstrap"
    out_dir.mkdir(parents=True, exist_ok=True)
    csv_path = out_dir / "p0_4b_st_cluster_bootstrap.csv"
    json_path = out_dir / "p0_4b_st_cluster_bootstrap.json"
    pd.DataFrame(rows).to_csv(csv_path, index=False)
    with open(json_path, "w", encoding="utf-8") as fh:
        json.dump(details, fh, ensure_ascii=False, indent=2)
    print(pd.DataFrame(rows).to_string(index=False))
    print(f"\nwrote {csv_path}")
    print(f"wrote {json_path}")


if __name__ == "__main__":
    main()
