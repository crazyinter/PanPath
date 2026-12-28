#!/usr/bin/env python3
"""P0-4 exact depth-matched prediction after raw-read downsampling/remapping.

Compares, for the same Liverpool isolates and frozen internal models:

* full-depth real reads;
* exact 300,000-pair downsampled real reads that were re-aligned from FASTQ;
* the original 300,000-pair wgsim simulated-read evidence.

The count-thinning branch is in ``p0_4_count_depth.py`` and answers a different,
approximate question; this script is the confirmatory raw-read analysis.
"""
from __future__ import annotations

import argparse
import json
import time

import numpy as np
from scipy.sparse import csr_matrix

from p0_common import CACHE_DIR, P0_ROOT, atomic_json, log, save_csv
import p0_4_count_depth as count_mod

OUT = P0_ROOT / "p0_4_real_depth"
PRED_DIR = OUT / "raw_predictions"
RAW_DIR = count_mod.ROOT / "data" / "06_external" / "liverpool" / "real_depth_evidence_300k"
PRED_DIR.mkdir(parents=True, exist_ok=True)

KEYS = [
    "real_full_graph", "real_full_linear",
    "depth_real_graph", "depth_real_linear",
    "wgsim_graph", "wgsim_linear",
]
N_BOOT = 1000
SEED = 20261226


def load_raw_arrays(isolates: list[str]):
    n_nodes = 22319
    g = np.zeros((len(isolates), n_nodes), dtype=np.int32)
    l = np.zeros_like(g)
    available = np.zeros(len(isolates), dtype=bool)
    source_pairs = np.zeros(len(isolates), dtype=np.int64)
    graph_assigned = np.zeros(len(isolates), dtype=np.int64)
    linear_assigned = np.zeros(len(isolates), dtype=np.int64)

    for i, iso in enumerate(isolates):
        path = RAW_DIR / f"{iso}.npz"
        if not path.exists():
            continue
        try:
            with np.load(path, allow_pickle=True) as d:
                if int(d["target_pairs"]) != 300_000 or int(d["g_reads"].sum()) <= 0:
                    continue
                g[i] = d["g_reads"].astype(np.int32)
                l[i] = d["l_reads"].astype(np.int32)
                source_pairs[i] = int(d["source_pairs"]) if "source_pairs" in d else -1
                graph_assigned[i] = int(d["g_reads"].sum())
                linear_assigned[i] = int(d["l_reads"].sum())
                available[i] = True
        except Exception as exc:
            log(f"skip invalid raw-depth NPZ {iso}: {exc!r}", "p0_4_raw_predict")

    meta = {
        "isolate": isolates,
        "available": available.tolist(),
        "source_pairs": source_pairs.tolist(),
        "graph_assigned": graph_assigned.tolist(),
        "linear_assigned": linear_assigned.tolist(),
    }
    return g, l, available, meta


def paired_bootstrap(y: np.ndarray, probs: dict[str, np.ndarray]) -> dict:
    rng = np.random.default_rng(SEED + 19)
    n = len(y)
    aps = {k: [] for k in probs}
    deltas = {
        "full_graph_minus_linear": ("real_full_graph", "real_full_linear"),
        "depth_graph_minus_linear": ("depth_real_graph", "depth_real_linear"),
        "wgsim_graph_minus_linear": ("wgsim_graph", "wgsim_linear"),
        "depth_minus_full_graph": ("depth_real_graph", "real_full_graph"),
        "depth_minus_full_linear": ("depth_real_linear", "real_full_linear"),
        "depth_minus_wgsim_graph": ("depth_real_graph", "wgsim_graph"),
        "depth_minus_wgsim_linear": ("depth_real_linear", "wgsim_linear"),
    }
    dvals = {k: [] for k in deltas}

    for _ in range(N_BOOT):
        idx = rng.integers(0, n, n)
        if len(np.unique(y[idx])) < 2:
            continue
        current = {}
        for k, p in probs.items():
            ap = count_mod.average_precision_score(y[idx], p[idx])
            aps[k].append(ap)
            current[k] = ap
        for name, (a, b) in deltas.items():
            dvals[name].append(current[a] - current[b])

    out = {}
    for k, vals in aps.items():
        out[k] = {
            "auprc": float(count_mod.average_precision_score(y, probs[k])),
            "bootstrap_ci95": [float(np.quantile(vals, 0.025)),
                               float(np.quantile(vals, 0.975))],
            "valid_bootstraps": len(vals),
        }
    for k, vals in dvals.items():
        out[k] = {
            "mean": float(np.mean(vals)),
            "bootstrap_ci95": [float(np.quantile(vals, 0.025)),
                              float(np.quantile(vals, 0.975))],
        }
    return out


def predict_drug(drug, y, ids, ext, raw_g, raw_l, models):
    iso_pos = {x: i for i, x in enumerate(ext["isolates"])}
    idx = np.array([iso_pos[x] for x in ids], dtype=int)
    probs = {}
    arrays = {"isolate": np.array(ids), "y": y}

    matrices = {
        "real_full_graph": csr_matrix((ext["g_real"][idx] > 0).astype(np.uint8)),
        "real_full_linear": csr_matrix((ext["l_real"][idx] > 0).astype(np.uint8)),
        "depth_real_graph": csr_matrix((raw_g[idx] > 0).astype(np.uint8)),
        "depth_real_linear": csr_matrix((raw_l[idx] > 0).astype(np.uint8)),
        "wgsim_graph": csr_matrix(ext["g_sim"][idx]),
        "wgsim_linear": csr_matrix(ext["l_sim"][idx]),
    }
    for key, X in matrices.items():
        view = "graph" if key.endswith("graph") else "linear"
        p = models[(drug, view)].predict_proba(X)[:, 1]
        probs[key] = p
        arrays[f"prob_{key}"] = p

    metrics = {
        key: count_mod.metric_bundle(y, probs[key])
        for key in KEYS if len(np.unique(y)) == 2
    }
    bootstrap = paired_bootstrap(y, probs)
    return metrics, bootstrap, arrays


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--drugs", nargs="*", default=count_mod.TARGETS)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    ext = count_mod.load_external_arrays()
    raw_g, raw_l, raw_available, raw_meta = load_raw_arrays(ext["isolates"])
    atomic_json(OUT / "raw_depth_metadata.json", raw_meta)
    labels_all = count_mod.load_labels(ext["isolates"])

    requested = [d for d in args.drugs if d in count_mod.TARGETS]
    gids = json.loads((CACHE_DIR / "gids.json").read_text(encoding="utf-8"))
    models = count_mod.fit_internal_models(gids, requested)

    all_metrics, all_ci = {}, {}
    for drug in requested:
        if drug not in labels_all:
            continue
        y0, ids0 = labels_all[drug]
        iso_pos = {x: i for i, x in enumerate(ext["isolates"])}
        keep = np.array([raw_available[iso_pos[x]] for x in ids0], dtype=bool)
        ids = [x for x, ok in zip(ids0, keep) if ok]
        y = y0[keep]
        if len(ids) < 20 or len(np.unique(y)) < 2:
            log(f"skip {drug}: n={len(ids)}", "p0_4_raw_predict")
            continue

        path = PRED_DIR / f"{drug.replace('/', '_').replace(' ', '_')}.npz"
        if path.exists() and not args.force:
            with np.load(path, allow_pickle=True) as d:
                all_metrics[drug] = json.loads(d["metrics_json"].item())
                all_ci[drug] = json.loads(d["bootstrap_json"].item())
            log(f"skip completed {drug}", "p0_4_raw_predict")
            continue

        t0 = time.time()
        metrics, ci, arrays = predict_drug(
            drug, y, ids, ext, raw_g, raw_l, models)
        all_metrics[drug] = metrics
        all_ci[drug] = ci

        tmp = path.with_suffix(".tmp.npz")
        np.savez_compressed(
            tmp, drug=drug,
            metrics_json=json.dumps(metrics),
            bootstrap_json=json.dumps(ci),
            **{k: v for k, v in arrays.items() if isinstance(v, np.ndarray)},
        )
        tmp.replace(path)
        atomic_json(OUT / "p0_4_raw_drug_metrics.json", all_metrics)
        atomic_json(OUT / "p0_4_raw_bootstrap.json", all_ci)
        log(f"completed raw-depth {drug} n={len(ids)} in {time.time()-t0:.1f}s",
            "p0_4_raw_predict")

    rows = []
    for drug, metrics in all_metrics.items():
        row = {"drug": drug}
        for key in KEYS:
            if key in metrics:
                row[f"{key}_auprc"] = metrics[key]["auprc"]
                row[f"{key}_auroc"] = metrics[key]["auroc"]
                row[f"{key}_bacc"] = metrics[key]["balanced_accuracy"]
        rows.append(row)
    if rows:
        fields = ["drug"] + [
            f"{key}_{m}" for key in KEYS
            for m in ("auprc", "auroc", "bacc")
        ]
        save_csv(OUT / "p0_4_raw_drug_summary.csv", fields, rows)

    macro = {}
    for key in KEYS:
        vals = [m[key]["auprc"] for m in all_metrics.values() if key in m]
        if vals:
            macro[key] = {"macro_auprc_mean": float(np.mean(vals)), "n_drugs": len(vals)}
    delta_names = [
        "full_graph_minus_linear", "depth_graph_minus_linear",
        "wgsim_graph_minus_linear", "depth_minus_full_graph",
        "depth_minus_full_linear", "depth_minus_wgsim_graph",
        "depth_minus_wgsim_linear",
    ]
    for name in delta_names:
        vals = [ci[name]["mean"] for ci in all_ci.values() if name in ci]
        if vals:
            macro[name] = {"macro_mean": float(np.mean(vals)), "n_drugs": len(vals)}
    atomic_json(OUT / "p0_4_raw_macro_summary.json", macro)
    log(f"raw macro summary: {json.dumps(macro, indent=2)}", "p0_4_raw_predict")


if __name__ == "__main__":
    main()
