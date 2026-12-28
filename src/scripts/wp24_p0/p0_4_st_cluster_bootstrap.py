#!/usr/bin/env python3
"""Whole-sequence-type block bootstrap for P0-4 external predictions.

The default cluster unit is an exact MLST sequence type.  Resampling is done by
cluster rather than by isolate so that closely related isolates are not treated
as independent observations.

Two missing-data scopes are reported:

* ``known_st``: only isolates with a valid ST are retained (primary analysis);
* ``missing_as_singleton``: unmatched/missing ST isolates are retained as
  one-isolate pseudo-clusters (sensitivity analysis; these are not biological
  ST clusters).

This script reads saved external prediction NPZ files and therefore does not
retrain any model.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score

ROOT = Path(__file__).resolve().parents[3]
DEFAULT_PANEL = ROOT / "data/05_results/wp24_p0_controls/p0_4_external_panel"
DEFAULT_ST_MAP = ROOT / "data/06_external/liverpool/st_mlst/liverpool_st_map.csv"
SEED = 2026122701
INVALID_ST = {"", "-", "NA", "N/A", "nan", "None", "unknown"}


def load_st_map(path: Path) -> dict[str, str]:
    df = pd.read_csv(path, dtype=str)
    id_col = next((c for c in ("isolate", "genome_id", "id", "sample") if c in df.columns), None)
    st_col = next((c for c in ("st", "sequence_type", "mlst", "ST") if c in df.columns), None)
    if id_col is None or st_col is None:
        raise ValueError(f"Could not identify isolate/ST columns in {path}: {df.columns.tolist()}")
    out = {}
    for _, row in df[[id_col, st_col]].dropna().iterrows():
        isolate = str(row[id_col]).strip()
        st = str(row[st_col]).strip()
        if isolate and isolate.lower() != "nan":
            out[isolate] = st
    return out


def is_known_st(value: str | None) -> bool:
    return value is not None and str(value).strip() not in INVALID_ST


def cluster_indices(clusters: np.ndarray) -> tuple[list[np.ndarray], list[str]]:
    labels = pd.unique(clusters)
    groups = [np.flatnonzero(clusters == label) for label in labels]
    return groups, [str(x) for x in labels]


def bootstrap_one(y: np.ndarray, pg: np.ndarray, pl: np.ndarray,
                  group_idx: list[np.ndarray], n_boot: int,
                  rng: np.random.Generator) -> dict:
    n_clusters = len(group_idx)
    graph_aps: list[float] = []
    linear_aps: list[float] = []
    deltas: list[float] = []
    used = 0
    for _ in range(n_boot):
        chosen = rng.integers(0, n_clusters, size=n_clusters)
        idx = np.concatenate([group_idx[j] for j in chosen])
        if len(np.unique(y[idx])) < 2:
            continue
        ag = average_precision_score(y[idx], pg[idx])
        al = average_precision_score(y[idx], pl[idx])
        graph_aps.append(float(ag))
        linear_aps.append(float(al))
        deltas.append(float(ag - al))
        used += 1

    def ci(values: list[float]) -> list[float | None]:
        if not values:
            return [None, None]
        return [float(np.quantile(values, 0.025)), float(np.quantile(values, 0.975))]

    sizes = np.asarray([len(g) for g in group_idx], dtype=float)
    return {
        "n_clusters": int(n_clusters),
        "cluster_size_median": float(np.median(sizes)),
        "cluster_size_max": int(sizes.max()),
        "valid_bootstraps": int(used),
        "graph_ap_mean": float(np.mean(graph_aps)) if graph_aps else None,
        "linear_ap_mean": float(np.mean(linear_aps)) if linear_aps else None,
        "delta_ap_mean": float(np.mean(deltas)) if deltas else None,
        "graph_ci95": ci(graph_aps),
        "linear_ci95": ci(linear_aps),
        "delta_ci95": ci(deltas),
        "delta_distribution": deltas,
    }


def evaluate_scope(scope: str, ids: np.ndarray, y: np.ndarray,
                   pg: np.ndarray, pl: np.ndarray, st_map: dict[str, str],
                   n_boot: int, seed: int) -> tuple[dict, np.ndarray]:
    if scope == "known_st":
        mask = np.array([is_known_st(st_map.get(str(x))) for x in ids], dtype=bool)
        clusters = np.array([st_map[str(x)].strip() for x in ids[mask]], dtype=object)
    elif scope == "missing_as_singleton":
        mask = np.ones(len(ids), dtype=bool)
        clusters = np.array([
            st_map[str(x)].strip() if is_known_st(st_map.get(str(x)))
            else f"__singleton__::{x}"
            for x in ids
        ], dtype=object)
    else:
        raise ValueError(scope)

    y_s, pg_s, pl_s = y[mask], pg[mask], pl[mask]
    groups, labels = cluster_indices(clusters)
    rng = np.random.default_rng(seed)
    result = bootstrap_one(y_s, pg_s, pl_s, groups, n_boot, rng)
    result.update({
        "scope": scope,
        "n": int(mask.sum()),
        "n_pos": int(y_s.sum()),
        "n_missing_or_excluded": int(len(ids) - mask.sum()) if scope == "known_st" else 0,
        "cluster_labels": labels,
    })
    return result, mask


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--panel-dir", type=Path, default=DEFAULT_PANEL)
    ap.add_argument("--st-map", type=Path, default=DEFAULT_ST_MAP)
    ap.add_argument("--output-dir", type=Path, default=None)
    ap.add_argument("--n-boot", type=int, default=2000)
    args = ap.parse_args()

    out_dir = args.output_dir or (args.panel_dir / "st_cluster_bootstrap")
    out_dir.mkdir(parents=True, exist_ok=True)
    st_map = load_st_map(args.st_map)
    pred_dir = args.panel_dir / "external_predictions"
    files = sorted(pred_dir.glob("*.npz"))
    if not files:
        raise FileNotFoundError(f"No prediction NPZ files in {pred_dir}")

    rows = []
    details = {"seed": SEED, "n_boot": args.n_boot, "st_map": str(args.st_map), "drugs": {}}
    macro_distributions: dict[str, list[list[float]]] = {
        "known_st": [], "missing_as_singleton": []
    }

    for fi, path in enumerate(files):
        with np.load(path, allow_pickle=True) as d:
            drug = str(d["drug"])
            ids = d["isolate"].astype(str)
            y = d["y"].astype(int)
            pg = d["graph_probability"].astype(float)
            pl = d["linear_probability"].astype(float)

        details["drugs"][drug] = {"file": path.name, "scopes": {}}
        for si, scope in enumerate(("known_st", "missing_as_singleton")):
            seed = SEED + fi * 101 + si * 10007
            res, mask = evaluate_scope(scope, ids, y, pg, pl, st_map, args.n_boot, seed)
            dist = res.pop("delta_distribution")
            details["drugs"][drug]["scopes"][scope] = res
            details["drugs"][drug]["scopes"][scope]["matched_isolates"] = ids[mask].tolist()
            if res["valid_bootstraps"] > 0:
                macro_distributions[scope].append(dist)
            rows.append({
                "drug": drug,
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

    # Conditional macro distribution: within each bootstrap replicate and drug,
    # resample ST clusters independently, then average drug deltas.
    for scope, drug_dists in macro_distributions.items():
        if not drug_dists:
            continue
        m = min(len(x) for x in drug_dists)
        arr = np.asarray([x[:m] for x in drug_dists], dtype=float)
        macro = arr.mean(axis=0)
        row = {
            "drug": "__macro_mean_independent_cluster_resampling__",
            "scope": scope,
            "n": "", "n_pos": "", "n_clusters": "", "cluster_size_median": "",
            "valid_bootstraps": int(m),
            "graph_ap_mean": "", "linear_ap_mean": "",
            "delta_ap_mean": float(np.mean(macro)),
            "delta_ci_low": float(np.quantile(macro, 0.025)),
            "delta_ci_high": float(np.quantile(macro, 0.975)),
            "n_missing_or_excluded": "",
        }
        rows.append(row)
        details.setdefault("macro", {})[scope] = {
            "n_drugs": arr.shape[0],
            "valid_bootstraps": int(m),
            "delta_ap_mean": row["delta_ap_mean"],
            "delta_ci95": [row["delta_ci_low"], row["delta_ci_high"]],
            "note": "Conditional on the eight-drug panel; clusters are resampled within each drug and drug composition is not resampled.",
        }

    df = pd.DataFrame(rows)
    csv_path = out_dir / "p0_4a_st_cluster_bootstrap.csv"
    json_path = out_dir / "p0_4a_st_cluster_bootstrap.json"
    df.to_csv(csv_path, index=False)
    with open(json_path, "w", encoding="utf-8") as fh:
        json.dump(details, fh, ensure_ascii=False, indent=2)
    print(df.to_string(index=False))
    print(f"\nwrote {csv_path}")
    print(f"wrote {json_path}")


if __name__ == "__main__":
    main()
