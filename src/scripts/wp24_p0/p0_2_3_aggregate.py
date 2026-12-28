#!/usr/bin/env python3
"""Aggregate completed P0-2/P0-3 OOF units into tables and bootstrap CIs.

The aggregator is safe to run while workers are still producing atomic NPZ
files.  It reports only currently readable completed units.
"""
from __future__ import annotations

import argparse
import json
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score

from p0_common import (
    CACHE_DIR,
    OOF_DIR,
    P0_ROOT,
    groups_for,
    load_st_map,
    log,
    save_csv,
)

OUT = P0_ROOT / "p0_2_3_dimension_prevalence"
DEFAULT_PRED_DIR = OUT / "predictions_gpu"
BOOT_DIR = OUT / "bootstrap"
BOOT_DIR.mkdir(parents=True, exist_ok=True)

KEY_K = 4128
PART_K = 2000
KEY_FRACTION = 0.20
N_BOOT = 500
SEED = 20261227


def parse_unit(unit_id: str) -> dict:
    u = str(unit_id)
    if u in {"frozen_graph", "graph_full", "gpu_graph_full"}:
        return {"family": "full_graph", "rule": "full", "k": np.nan, "seed": np.nan}
    if u in {"frozen_linear", "linear_full", "gpu_linear_full"}:
        return {"family": "full_linear", "rule": "linear", "k": np.nan, "seed": np.nan}
    m = re.fullmatch(r"(trainprev|globalprev)_f([0-9.]+)_k(\d+)", u)
    if m:
        kind, frac, k = m.groups()
        return {"family": kind, "rule": kind, "fraction": float(frac),
                "k": int(k), "seed": np.nan}
    m = re.fullmatch(r"(random|mgmatched)_k(\d+)_s(\d+)", u)
    if m:
        kind, k, seed = m.groups()
        return {"family": kind, "rule": kind, "k": int(k), "seed": int(seed)}
    m = re.fullmatch(r"partrand_([PSC])_k(\d+)_s(\d+)", u)
    if m:
        part, k, seed = m.groups()
        return {"family": "partition_random", "rule": f"partition_{part}",
                "partition": part, "k": int(k), "seed": int(seed)}
    return {"family": "other", "rule": u, "k": np.nan, "seed": np.nan}


def load_units(pred_dir) -> tuple[pd.DataFrame, dict[tuple, dict]]:
    pred_dir = Path(pred_dir)
    rows = []
    arrays: dict[tuple, dict] = {}
    for path in sorted(pred_dir.glob("*/*.npz")):
        try:
            d = np.load(path, allow_pickle=True)
            drug = str(d["drug"])
            unit_id = str(d["unit_id"])
            meta = parse_unit(unit_id)
            row = {
                "prefix": path.parent.name,
                "drug": drug,
                "unit_id": unit_id,
                "solver": "frozen_sklearn" if unit_id.startswith("frozen_") else "gpu_torch",
                "ap": float(d["ap"]),
                "n_columns": int(d["n_columns"]) if "n_columns" in d else np.nan,
                "converged": bool(d["converged"]) if "converged" in d else True,
                "elapsed_sec": float(d["elapsed_sec"]) if "elapsed_sec" in d else np.nan,
                "path": str(path),
                **meta,
            }
            rows.append(row)
            key = (path.parent.name, drug, unit_id)
            arrays[key] = {
                "y": d["y"].astype(int),
                "oof": d["oof"].astype(float),
                "fold": d["fold"].astype(int) if "fold" in d else None,
                "rows": d["rows"] if "rows" in d else None,
            }
        except Exception as exc:
            log(f"skip unreadable {path.name}: {exc}", "p0_2_3_agg")
    df = pd.DataFrame(rows)
    if not df.empty:
        save_csv(OUT / "p0_2_3_unit_aps.csv", df.columns, df.to_dict("records"))
    return df, arrays


def macro_summary(df: pd.DataFrame) -> pd.DataFrame:
    if df.empty:
        return df
    group_cols = ["prefix", "solver", "family", "rule", "fraction", "k", "seed"]
    group_cols = [c for c in group_cols if c in df.columns]
    summ = (df.groupby(group_cols, dropna=False)
              .agg(n_drugs=("drug", "nunique"),
                   macro_ap_mean=("ap", "mean"),
                   macro_ap_sd=("ap", "std"),
                   macro_ap_q025=("ap", lambda x: float(np.quantile(x, 0.025))),
                   macro_ap_q975=("ap", lambda x: float(np.quantile(x, 0.975))),
                   convergence_failures=("converged", lambda x: int((~x).sum())))
              .reset_index())
    summ.to_csv(OUT / "p0_2_3_macro_summary.csv", index=False)
    return summ


def averaged_seed_oof(arrays: dict, prefix: str, drug: str,
                      matcher) -> tuple[np.ndarray, np.ndarray] | None:
    oofs, y = [], None
    for (pre, dr, uid), v in arrays.items():
        if pre == prefix and dr == drug and matcher(uid):
            oofs.append(v["oof"])
            y = v["y"]
    if not oofs:
        return None
    mat = np.vstack(oofs)
    # All units for a drug share the same sample order/folds.
    return y, mat.mean(axis=0)


def st_bootstrap(y: np.ndarray, oof: np.ndarray, groups: np.ndarray,
                 rng: np.random.Generator) -> dict:
    uniq, inv = np.unique(groups, return_inverse=True)
    rows = [np.flatnonzero(inv == i) for i in range(len(uniq))]
    vals = []
    for _ in range(N_BOOT):
        chosen = rng.integers(0, len(rows), len(rows))
        idx = np.concatenate([rows[i] for i in chosen])
        if len(np.unique(y[idx])) == 2:
            vals.append(average_precision_score(y[idx], oof[idx]))
    vals = np.asarray(vals)
    return {"ap": float(average_precision_score(y, oof)),
            "st_ci95": [float(np.quantile(vals, 0.025)),
                         float(np.quantile(vals, 0.975))],
            "n_st_groups": int(len(uniq)),
            "valid_bootstraps": int(len(vals))}


PAIRED_COMPARISONS = [
    ("graph_minus_linear", "full_graph", "full_linear"),
    ("graph_minus_trainprev_k4464", "full_graph", "trainprev_k4464"),
    ("graph_minus_globalprev_k4464", "full_graph", "globalprev_k4464"),
    ("graph_minus_random_k4128", "full_graph", "random_k4128_seedavg"),
    ("graph_minus_mgmatched_k4128", "full_graph", "mgmatched_k4128_seedavg"),
]


def _ap_delta(y: np.ndarray, score_a: np.ndarray, score_b: np.ndarray,
              idx: np.ndarray | None = None) -> float:
    if idx is None:
        idx = np.arange(len(y))
    yy = y[idx]
    if len(np.unique(yy)) < 2:
        return np.nan
    return float(
        average_precision_score(yy, score_a[idx])
        - average_precision_score(yy, score_b[idx])
    )


def macro_paired_bootstrap(bundles: dict, rng: np.random.Generator,
                           n_boot: int = N_BOOT) -> tuple[dict, list[dict]]:
    """Paired macro-AP differences with drug and drug-within-ST resampling."""
    output = {}
    long_rows = []

    for label, method_a, method_b in PAIRED_COMPARISONS:
        drugs = []
        point_deltas = []
        cluster_index = {}

        for drug, bundle in bundles.items():
            methods = bundle["methods"]
            if method_a not in methods or method_b not in methods:
                continue
            y = bundle["y"]
            oof_a = methods[method_a]["_oof"]
            oof_b = methods[method_b]["_oof"]
            if len(oof_a) != len(y) or len(oof_b) != len(y):
                continue

            delta = _ap_delta(y, oof_a, oof_b)
            if not np.isfinite(delta):
                continue

            drugs.append(drug)
            point_deltas.append(delta)
            groups = bundle.get("groups")
            if groups is not None and len(groups) == len(y):
                uniq, inv = np.unique(groups, return_inverse=True)
                cluster_index[drug] = [
                    np.flatnonzero(inv == i) for i in range(len(uniq))
                ]
            long_rows.append({
                "drug": drug,
                "comparison": label,
                "method_a": method_a,
                "method_b": method_b,
                "ap_a": methods[method_a]["ap"],
                "ap_b": methods[method_b]["ap"],
                "paired_delta": delta,
                "n_st_groups": len(cluster_index.get(drug, [])),
            })

        if not drugs:
            continue

        point_deltas = np.asarray(point_deltas, dtype=float)
        drug_boot = []
        hierarchical_boot = []
        cluster_drugs = [d for d in drugs if d in cluster_index]

        for _ in range(n_boot):
            chosen = rng.integers(0, len(drugs), len(drugs))
            drug_boot.append(float(point_deltas[chosen].mean()))

            if cluster_drugs:
                vals = []
                for _j in range(len(cluster_drugs)):
                    drug = cluster_drugs[rng.integers(0, len(cluster_drugs))]
                    bundle = bundles[drug]
                    rows = cluster_index[drug]
                    chosen_clusters = rng.integers(0, len(rows), len(rows))
                    idx = np.concatenate([rows[c] for c in chosen_clusters])
                    methods = bundle["methods"]
                    delta = _ap_delta(
                        bundle["y"],
                        methods[method_a]["_oof"],
                        methods[method_b]["_oof"],
                        idx,
                    )
                    if np.isfinite(delta):
                        vals.append(delta)
                if vals:
                    hierarchical_boot.append(float(np.mean(vals)))

        entry = {
            "method_a": method_a,
            "method_b": method_b,
            "n_drugs": int(len(drugs)),
            "macro_delta": float(point_deltas.mean()),
            "median_drug_delta": float(np.median(point_deltas)),
            "n_positive_drugs": int((point_deltas > 0).sum()),
            "n_negative_drugs": int((point_deltas < 0).sum()),
            "drug_bootstrap_ci95": [
                float(np.quantile(drug_boot, 0.025)),
                float(np.quantile(drug_boot, 0.975)),
            ],
            "drug_bootstrap_valid": int(len(drug_boot)),
        }
        if hierarchical_boot:
            entry["hierarchical_drug_st_ci95"] = [
                float(np.quantile(hierarchical_boot, 0.025)),
                float(np.quantile(hierarchical_boot, 0.975)),
            ]
            entry["hierarchical_bootstrap_valid"] = int(len(hierarchical_boot))
            entry["hierarchical_note"] = (
                "Each replicate resamples drugs and then ST clusters within "
                "each selected drug; both methods use identical resampled rows."
            )
        output[label] = entry

    return output, long_rows


def key_bootstrap(df: pd.DataFrame, arrays: dict) -> dict:
    st_map = load_st_map()
    all_gids = None
    gid_cache = CACHE_DIR / "gids.json"
    if gid_cache.exists():
        import json
        all_gids = json.loads(gid_cache.read_text(encoding="utf-8"))
    rng = np.random.default_rng(SEED)
    macro_rng = np.random.default_rng(SEED + 17)
    result = {}
    macro_paired = {}
    paired_rows = []
    if df.empty:
        return result

    for prefix in sorted(df.prefix.unique()):
        pdf = df[df.prefix == prefix]
        result[prefix] = {}
        bundles = {}
        for drug in sorted(pdf.drug.unique()):
            available_units = set(pdf.loc[pdf.drug == drug, "unit_id"])
            graph_full_unit = (
                "gpu_graph_full" if "gpu_graph_full" in available_units
                else "graph_full" if "graph_full" in available_units
                else "frozen_graph" if "frozen_graph" in available_units
                else None
            )
            linear_full_unit = (
                "gpu_linear_full" if "gpu_linear_full" in available_units
                else "linear_full" if "linear_full" in available_units
                else "frozen_linear" if "frozen_linear" in available_units
                else None
            )
            methods = {
                "full_graph": (lambda u, target=graph_full_unit: u == target)
                if graph_full_unit else (lambda u: False),
                "full_linear": (lambda u, target=linear_full_unit: u == target)
                if linear_full_unit else (lambda u: False),
                "trainprev_k4464": lambda u: u == f"trainprev_f{KEY_FRACTION:.2f}_k4464",
                "globalprev_k4464": lambda u: u == f"globalprev_f{KEY_FRACTION:.2f}_k4464",
                "random_k4128_seedavg": lambda u: re.fullmatch(r"random_k4128_s\d+", u) is not None,
                "mgmatched_k4128_seedavg": lambda u: re.fullmatch(r"mgmatched_k4128_s\d+", u) is not None,
                "P_random_k2000_seedavg": lambda u: re.fullmatch(r"partrand_P_k2000_s\d+", u) is not None,
                "S_random_k2000_seedavg": lambda u: re.fullmatch(r"partrand_S_k2000_s\d+", u) is not None,
                "C_random_k2000_seedavg": lambda u: re.fullmatch(r"partrand_C_k2000_s\d+", u) is not None,
            }
            drug_res = {}
            base_groups = None
            for name, matcher in methods.items():
                avg = averaged_seed_oof(arrays, prefix, drug, matcher)
                if avg is None:
                    continue
                y, oof = avg
                # Need gids for ST groups.  Frozen NPZ has no gids in cache dict;
                # derive from original OOF file for old33.
                if prefix == "old33":
                    # arrays key contains unit; use fold length and load gids lazily below.
                    pass
                drug_res[name] = {"ap": float(average_precision_score(y, oof))}
                # Save averaged OOF; group bootstrap is completed after gid lookup.
                drug_res[name]["_y"] = y
                drug_res[name]["_oof"] = oof
            if not drug_res:
                continue

            sample_rows = None
            for (pre, dr, uid), v in arrays.items():
                if pre == prefix and dr == drug and v.get("rows") is not None and len(v["rows"]):
                    sample_rows = v["rows"]
                    break

            gid_list = None
            if sample_rows is not None and all_gids is not None:
                gid_list = [all_gids[int(i)] for i in sample_rows]
            elif prefix == "old33":
                # Frozen copied units intentionally do not duplicate row indices;
                # locate the original OOF file by its stored antibiotic name.
                for npz in OOF_DIR.glob("*.npz"):
                    d = np.load(npz, allow_pickle=True)
                    if str(d["antibiotic"]) == drug:
                        gid_list = [str(x) for x in d["gids"]]
                        break
            groups = groups_for(gid_list, st_map) if gid_list is not None else None
            bundles[drug] = {
                "y": next(iter(drug_res.values()))["_y"],
                "groups": groups,
                "methods": drug_res,
            }

            out_drug = {}
            for name, v in drug_res.items():
                if groups is not None and len(groups) == len(v["_y"]):
                    boot = st_bootstrap(v["_y"], v["_oof"], groups, rng)
                else:
                    boot = {"ap": v["ap"], "st_ci95": [None, None],
                            "note": "ST groups unavailable; point estimate only"}
                out_drug[name] = boot
            result[prefix][drug] = out_drug
        log(f"bootstrap {prefix}: {len(result[prefix])} drugs", "p0_2_3_agg")
        prefix_macro, prefix_rows = macro_paired_bootstrap(bundles, macro_rng)
        macro_paired[prefix] = prefix_macro
        for row in prefix_rows:
            row["prefix"] = prefix
            paired_rows.append(row)
        log(f"macro paired bootstrap {prefix}: {len(prefix_macro)} comparisons",
            "p0_2_3_agg")

    if paired_rows:
        pd.DataFrame(paired_rows).to_csv(
            OUT / "p0_2_3_paired_drug_deltas.csv", index=False
        )
    with (OUT / "p0_2_3_macro_paired_bootstrap.json").open("w", encoding="utf-8") as fh:
        json.dump(macro_paired, fh, indent=2)

    # Remove temporary arrays and write JSON.
    import json
    def clean(obj):
        if isinstance(obj, dict):
            return {k: clean(v) for k, v in obj.items() if not k.startswith("_")}
        if isinstance(obj, list):
            return [clean(x) for x in obj]
        if isinstance(obj, (np.floating, float)):
            return float(obj)
        return obj

    with (OUT / "p0_2_3_key_bootstrap.json").open("w", encoding="utf-8") as fh:
        json.dump(clean(result), fh, indent=2)
    return clean(result)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pred-dir", default=str(DEFAULT_PRED_DIR),
                    help="NPZ prediction directory (default: predictions_gpu)")
    ap.add_argument("--no-bootstrap", action="store_true")
    args = ap.parse_args()
    pred_dir = Path(args.pred_dir)
    df, arrays = load_units(pred_dir)
    log(f"loaded {len(df)} completed units", "p0_2_3_agg")
    summ = macro_summary(df)
    log(f"macro groups={len(summ)}", "p0_2_3_agg")
    if not args.no_bootstrap:
        key_bootstrap(df, arrays)
    log(f"outputs in {OUT}", "p0_2_3_agg")


if __name__ == "__main__":
    main()
