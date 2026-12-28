#!/usr/bin/env python3
"""P0-4c: depth gradient and off-target stool-background replacement.

This is a count-level, checkpointed sensitivity analysis built on the exact
300,000-pair real-read mapping NPZs.  Node assigned counts are binomially
thinned to emulate lower target depth; a separately mapped real stool sample
(ERR10298189) supplies off-target gut-community reads.

Two related curves are evaluated for MEM:

* ``target_only``: target assigned reads thinned from 300k pairs to
  15k/30k/75k/150k/300k pairs.
* ``fixed_total_reads``: a 600k-read (300k paired-end equivalent) budget in
  which reduced target depth is replaced by stool background reads.

The method cannot reproduce raw-FASTQ re-alignment at >300k pairs and ignores
read-level multi-mapping identity; an exact raw subset remapping is a separate
confirmatory branch.  Outputs do not overwrite P0-4a/P0-4b results.
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix, vstack
from sklearn.metrics import average_precision_score

from p0_common import CACHE_DIR, OOF_DIR, P0_ROOT, atomic_json, log, save_csv
import p0_4b_read_aware as read_aware

ROOT = P0_ROOT.parents[2]
LIVERPOOL = ROOT / "data" / "06_external" / "liverpool"
EVIDENCE_DIR = LIVERPOOL / "real_depth_evidence_300k"
BACKGROUND_NPZ = ROOT / "data" / "04_external" / "real_evidence" / "ERR10298189.npz"
PANEL_NPZ = (
    P0_ROOT / "p0_4_external_panel_mem666" /
    "external_predictions" / "meropenem.npz"
)
OUT_DIR = P0_ROOT / "p0_4c_depth_background_mem666"

SEED = 2026122703
N_THIN_REPS = 20
N_BOOT = 2000
SOURCE_PAIRS = 300_000
READS_PER_PAIR = 2
TOTAL_READ_BUDGET = SOURCE_PAIRS * READS_PER_PAIR
# The stool FASTQ contains 1,012,566 single-end reads.
BACKGROUND_SOURCE_READS = 1_012_566
PAIR_DEPTHS = [15_000, 30_000, 75_000, 150_000, 300_000]
REPRESENTATIONS = ["binary", "log_count"]


def load_target_counts() -> tuple[list[str], np.ndarray, np.ndarray, np.ndarray]:
    with np.load(PANEL_NPZ, allow_pickle=True) as d:
        ids = d["isolate"].astype(str).tolist()
        y = d["y"].astype(int)

    g = np.zeros((len(ids), 22319), dtype=np.int32)
    l = np.zeros_like(g)
    missing = []
    for i, isolate in enumerate(ids):
        path = EVIDENCE_DIR / f"{isolate}.npz"
        if not path.exists():
            missing.append(isolate)
            continue
        with np.load(path, allow_pickle=True) as z:
            g[i] = z["g_reads"].astype(np.int32)
            l[i] = z["l_reads"].astype(np.int32)
    if missing:
        raise FileNotFoundError(f"Missing evidence for {len(missing)} isolates: {missing[:5]}")
    return ids, y, g, l


def load_background() -> tuple[np.ndarray, np.ndarray]:
    with np.load(BACKGROUND_NPZ, allow_pickle=True) as d:
        return d["g_reads"].astype(np.int32), d["l_reads"].astype(np.int32)


def thin_node_counts(counts: np.ndarray | csr_matrix, probability: float,
                     rng: np.random.Generator) -> csr_matrix:
    """Binomially thin nonzero assigned-count entries without dense RNG calls."""
    mat = csr_matrix(counts, dtype=np.int32, copy=True)
    if probability <= 0:
        mat.data = np.zeros_like(mat.data)
        return mat
    if probability >= 1:
        return mat
    mat.data = rng.binomial(mat.data, probability).astype(np.int32)
    mat.eliminate_zeros()
    return mat


def fit_fold_ensembles(gids: list[str], oof) -> dict:
    gid_pos = {g: i for i, g in enumerate(gids)}
    internal_idx = np.array([gid_pos[g] for g in oof["gids"].astype(str)], dtype=int)
    y = oof["y"].astype(int)
    fold = oof["fold"].astype(int)

    xg = read_aware.build_internal_count_matrix("g", gids)
    xl = read_aware.build_internal_count_matrix("l", gids)
    models = {}
    for representation in REPRESENTATIONS:
        for view, x_int in [("graph", xg), ("linear", xl)]:
            x_tr_all = read_aware.transform(x_int[internal_idx], representation)
            folds = []
            for k in sorted(np.unique(fold)):
                tr = fold != k
                model = read_aware.make_model(representation)
                model.fit(x_tr_all[tr], y[tr])
                folds.append(model)
            models[(representation, view)] = folds
            log(f"fitted {representation}/{view} five-fold ensemble", "p0_4c")
    return models


def predict_ensemble(models, representation: str, view: str,
                     count_matrix: csr_matrix) -> np.ndarray:
    x = read_aware.transform(count_matrix, representation)
    probs = []
    for model in models[(representation, view)]:
        probs.append(model.predict_proba(x)[:, 1])
    return np.mean(probs, axis=0)


def paired_bootstrap_delta(y: np.ndarray, pg: np.ndarray, pl: np.ndarray,
                           n_boot: int, seed: int) -> dict:
    rng = np.random.default_rng(seed)
    n = len(y)
    deltas = []
    graph_aps = []
    linear_aps = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        if len(np.unique(y[idx])) < 2:
            continue
        ag = average_precision_score(y[idx], pg[idx])
        al = average_precision_score(y[idx], pl[idx])
        graph_aps.append(ag)
        linear_aps.append(al)
        deltas.append(ag - al)
    return {
        "graph_ap": float(average_precision_score(y, pg)),
        "linear_ap": float(average_precision_score(y, pl)),
        "delta_ap": float(average_precision_score(y, pg) - average_precision_score(y, pl)),
        "delta_ci95": [float(np.quantile(deltas, 0.025)), float(np.quantile(deltas, 0.975))],
        "graph_bootstrap_mean": float(np.mean(graph_aps)),
        "linear_bootstrap_mean": float(np.mean(linear_aps)),
        "valid_bootstraps": len(deltas),
    }


def balanced_ap(y: np.ndarray, p: np.ndarray) -> float:
    weights = np.where(y == 1, (len(y) / (2 * max(int(y.sum()), 1))),
                       len(y) / (2 * max(int((y == 0).sum()), 1)))
    return float(average_precision_score(y, p, sample_weight=weights))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--thin-reps", type=int, default=N_THIN_REPS)
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    ap.add_argument("--out-dir", type=Path, default=OUT_DIR)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    out_dir = args.out_dir
    pred_dir = out_dir / "predictions"
    out_dir.mkdir(parents=True, exist_ok=True)
    pred_dir.mkdir(parents=True, exist_ok=True)
    progress_path = out_dir / "p0_4c_progress.json"

    ids, y, g_target, l_target = load_target_counts()
    bg_g, bg_l = load_background()
    gids = json.loads((CACHE_DIR / "gids.json").read_text(encoding="utf-8"))
    oof = np.load(OOF_DIR / "meropenem.npz", allow_pickle=True)
    models = fit_fold_ensembles(gids, oof)

    scenarios = []
    for pairs in PAIR_DEPTHS:
        target_reads = pairs * READS_PER_PAIR
        scenarios.append({
            "condition": "target_only",
            "target_pairs": pairs,
            "background_reads": 0,
            "target_read_fraction": target_reads / TOTAL_READ_BUDGET,
        })
        if target_reads < TOTAL_READ_BUDGET:
            bg_reads = TOTAL_READ_BUDGET - target_reads
            scenarios.append({
                "condition": "fixed_total_reads",
                "target_pairs": pairs,
                "background_reads": bg_reads,
                "target_read_fraction": target_reads / TOTAL_READ_BUDGET,
            })

    rows = []
    details = {
        "status": "running",
        "generated_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "n_isolates": len(ids),
        "n_R": int(y.sum()),
        "n_S": int((y == 0).sum()),
        "thin_replicates": args.thin_reps,
        "n_bootstrap": args.n_boot,
        "source_target_pairs": SOURCE_PAIRS,
        "total_read_budget": TOTAL_READ_BUDGET,
        "background": {
            "sample": "ERR10298189",
            "source_reads": BACKGROUND_SOURCE_READS,
            "graph_assigned": int(bg_g.sum()),
            "linear_assigned": int(bg_l.sum()),
            "note": "Single-end real stool metagenome; background counts binomially thinned by requested read count.",
        },
        "method_caveats": [
            "Target counts are binomially thinned from node-level assigned counts, not re-aligned from FASTQ.",
            "Multi-mapping best-hit identity and alignment score effects are not regenerated by thinning.",
            "Stool background is one real complex community and is not a separate human-DNA spike-in experiment.",
            "Bootstrap is isolate resampling within the MEM-enriched Liverpool cohort, not ST-cluster resampling.",
        ],
        "scenarios": {},
    }
    atomic_json(progress_path, {"status": "running", "n_scenarios": len(scenarios)})

    for si, sc in enumerate(scenarios):
        condition = sc["condition"]
        pairs = sc["target_pairs"]
        bg_reads = sc["background_reads"]
        tag = f"{condition}__pairs{pairs:06d}__bg{bg_reads:06d}"
        pred_path = pred_dir / f"{tag}.npz"

        if pred_path.exists() and not args.force:
            with np.load(pred_path, allow_pickle=True) as z:
                scenario_rows = json.loads(z["rows_json"].item())
                rows.extend(scenario_rows)
                details["scenarios"][tag] = json.loads(z["detail_json"].item())
            log(f"skip completed {tag}", "p0_4c")
            continue

        p_target = pairs / SOURCE_PAIRS
        p_bg = bg_reads / BACKGROUND_SOURCE_READS if bg_reads > 0 else 0.0
        rep_aps = {(rep, view): [] for rep in REPRESENTATIONS for view in ("graph", "linear")}
        mean_probs = {}

        t0 = time.time()
        for rep_i in range(args.thin_reps):
            rng = np.random.default_rng(SEED + si * 100003 + rep_i * 97)
            for view, target_full, bg_full in [
                ("graph", g_target, bg_g), ("linear", l_target, bg_l)
            ]:
                target_mat = thin_node_counts(target_full, p_target, rng)
                if bg_reads > 0:
                    bg_vec = thin_node_counts(bg_full, p_bg, rng).toarray().ravel()
                    bg_row = csr_matrix(bg_vec[None, :])
                    bg_tiled = vstack([bg_row] * target_mat.shape[0], format="csr")
                    target_mat = target_mat + bg_tiled
                for representation in REPRESENTATIONS:
                    p = predict_ensemble(models, representation, view, target_mat)
                    key = (representation, view)
                    mean_probs.setdefault(key, np.zeros(len(ids)))
                    mean_probs[key] += p / args.thin_reps
                    rep_aps[key].append(average_precision_score(y, p))

        scenario_rows = []
        scenario_detail = {"scenario": sc, "representations": {}}
        for representation in REPRESENTATIONS:
            pg = mean_probs[(representation, "graph")]
            pl = mean_probs[(representation, "linear")]
            boot = paired_bootstrap_delta(
                y, pg, pl, args.n_boot,
                SEED + 700000 + si * 1000 + REPRESENTATIONS.index(representation),
            )
            row = {
                **sc,
                "tag": tag,
                "representation": representation,
                "n": len(ids),
                "n_R": int(y.sum()),
                "n_S": int((y == 0).sum()),
                "graph_ap": boot["graph_ap"],
                "linear_ap": boot["linear_ap"],
                "delta_ap": boot["delta_ap"],
                "delta_ci_low": boot["delta_ci95"][0],
                "delta_ci_high": boot["delta_ci95"][1],
                "graph_balanced_ap": balanced_ap(y, pg),
                "linear_balanced_ap": balanced_ap(y, pl),
                "graph_thin_rep_ap_sd": float(np.std(rep_aps[(representation, "graph")], ddof=1)),
                "linear_thin_rep_ap_sd": float(np.std(rep_aps[(representation, "linear")], ddof=1)),
                "elapsed_sec": time.time() - t0,
            }
            scenario_rows.append(row)
            rows.append(row)
            scenario_detail["representations"][representation] = {
                **boot,
                "graph_balanced_ap": row["graph_balanced_ap"],
                "linear_balanced_ap": row["linear_balanced_ap"],
                "graph_thin_rep_ap_sd": row["graph_thin_rep_ap_sd"],
                "linear_thin_rep_ap_sd": row["linear_thin_rep_ap_sd"],
            }
            log(
                f"{tag} {representation}: G/L={boot['graph_ap']:.4f}/"
                f"{boot['linear_ap']:.4f} Δ={boot['delta_ap']:+.4f} "
                f"CI[{boot['delta_ci95'][0]:+.4f},{boot['delta_ci95'][1]:+.4f}]",
                "p0_4c",
            )

        arrays = {
            "ids": np.asarray(ids), "y": y,
            "rows_json": json.dumps(scenario_rows),
            "detail_json": json.dumps(scenario_detail),
        }
        for (representation, view), p in mean_probs.items():
            arrays[f"prob_{representation}_{view}"] = p
        tmp = pred_path.with_suffix(".tmp.npz")
        np.savez_compressed(tmp, **arrays)
        tmp.replace(pred_path)

        details["scenarios"][tag] = scenario_detail
        details["status"] = "running"
        details["updated_at"] = time.strftime("%Y-%m-%d %H:%M:%S")
        atomic_json(out_dir / "p0_4c_details.json", details)
        save_csv(
            out_dir / "p0_4c_metrics_long.csv",
            list(rows[0].keys()),
            rows,
        )
        atomic_json(progress_path, {
            "status": "running",
            "completed_scenarios": si + 1,
            "total_scenarios": len(scenarios),
            "last_tag": tag,
            "updated_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        })

    details["status"] = "complete"
    details["finished_at"] = time.strftime("%Y-%m-%d %H:%M:%S")
    atomic_json(out_dir / "p0_4c_details.json", details)
    save_csv(out_dir / "p0_4c_metrics_long.csv", list(rows[0].keys()), rows)
    atomic_json(out_dir / "p0_4c_summary.json", {
        "status": "complete",
        "n_scenarios": len(scenarios),
        "n_isolates": len(ids),
        "thin_replicates": args.thin_reps,
        "n_bootstrap": args.n_boot,
        "output_csv": "p0_4c_metrics_long.csv",
    })
    atomic_json(progress_path, {
        "status": "complete",
        "completed_scenarios": len(scenarios),
        "total_scenarios": len(scenarios),
        "finished_at": details["finished_at"],
    })
    print(pd.DataFrame(rows).to_string(index=False))


if __name__ == "__main__":
    main()
