#!/usr/bin/env python3
"""Train fixed-fold cumulative partition models for P0-6 references.

For every resampled construction reference this evaluates three nested
coordinate sets:

* P: persistent nodes only;
* PS: persistent + shell nodes;
* all: persistent + shell + cloud nodes.

The models, folds, regularization and seeds exactly match P0-5.  In addition
to full-matrix AP, the script writes per-drug cumulative predictions so that
the fixed-order shell share can be recomputed for every rebuilt reference.

Reference IDs:

* ``r01`` ...: P0-6 random same-k construction replicates;
* ``greedy_k40``: original oracle greedy k=40 P0-5 evidence/anchors;
* ``greedy_k308``: original 308-genome anchor and legacy full evidence.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score

from p0_common import OOF_DIR, ROOT, atomic_json, save_csv
from p0_5_train_eval import cohort_gids, load_matrix

P05 = ROOT / "data/05_results/wp24_p0_controls/p0_5_budget_rebuild"
P06 = ROOT / "data/05_results/wp24_p0_controls/p0_6_reference_resampling"
P06_EVID = P06 / "evidence"
P06_PRED = P06 / "predictions"
P06_ANCHOR = P06 / "anchors"
OLD_EVID = ROOT / "data/04_external/full_evidence"
OLD_ANCHOR = ROOT / "data/03_processed/anchor_308"
SEED = 20261226
FEATURE_SETS = ("P", "PS", "all")


def read_partitions(mapping_path: Path, n_nodes: int) -> dict[str, np.ndarray]:
    groups: dict[str, list[int]] = {
        "persistent": [], "shell": [], "cloud": []
    }
    seen: dict[int, str] = {}
    with gzip.open(mapping_path, "rt") as fh:
        for row in csv.DictReader(fh):
            node = int(row["node"])
            partition = row["partition"]
            if partition not in groups:
                continue
            old = seen.get(node)
            if old is not None and old != partition:
                raise ValueError(f"node {node} has conflicting partitions {old}/{partition}")
            if old is None:
                seen[node] = partition
                groups[partition].append(node)

    for p, nodes in groups.items():
        if nodes and (min(nodes) < 0 or max(nodes) >= n_nodes):
            raise ValueError(f"{p} contains node outside [0,{n_nodes})")
    p_idx = np.asarray(sorted(groups["persistent"]), dtype=np.int32)
    s_idx = np.asarray(sorted(groups["shell"]), dtype=np.int32)
    c_idx = np.asarray(sorted(groups["cloud"]), dtype=np.int32)
    all_idx = np.arange(n_nodes, dtype=np.int32)
    return {
        "P": p_idx,
        "PS": np.concatenate([p_idx, s_idx]) if s_idx.size else p_idx,
        "all": all_idx,
    }


def resolve_reference(rid: str) -> dict:
    if rid == "greedy_k308":
        return {
            "reference_id": rid,
            "k": 308,
            "n_family_nodes": 22319,
            "evidence_dir": OLD_EVID,
            "anchor_mapping": OLD_ANCHOR / "anchor_mapping.csv.gz",
            "metadata": None,
            "legacy_simulation": True,
        }
    if rid.startswith("greedy_k"):
        k = rid.replace("greedy_k", "")
        meta_path = P05 / f"reference_k{k}.json"
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
        return {
            "reference_id": rid,
            "k": int(k),
            "n_family_nodes": int(meta["n_family_nodes"]),
            "evidence_dir": P05 / "evidence" / f"k{k}",
            "anchor_mapping": P05 / f"anchors" / f"k{k}" / "anchor_mapping.csv.gz",
            "metadata": meta,
            "legacy_simulation": False,
        }

    meta_path = P06 / "replicates" / f"reference_{rid}.json"
    meta = json.loads(meta_path.read_text(encoding="utf-8"))
    return {
        "reference_id": rid,
        "k": int(meta["k"]),
        "n_family_nodes": int(meta["n_family_nodes"]),
        "evidence_dir": P06_EVID / rid,
        "anchor_mapping": P06_ANCHOR / rid / "anchor_mapping.csv.gz",
        "metadata": meta,
        "legacy_simulation": False,
    }


def fit_oof(X, idx: np.ndarray, y: np.ndarray, fold: np.ndarray,
            cols: np.ndarray) -> tuple[np.ndarray, float]:
    oof = np.full(len(y), np.nan, dtype=np.float64)
    Xsub = X[idx][:, cols]
    for f in np.unique(fold):
        tr = fold != f
        te = fold == f
        if len(np.unique(y[tr])) < 2 or len(np.unique(y[te])) < 2:
            continue
        clf = LogisticRegression(
            C=1.0, class_weight="balanced", max_iter=2000,
            solver="lbfgs", random_state=SEED,
        )
        clf.fit(Xsub[tr], y[tr])
        oof[te] = clf.predict_proba(Xsub[te])[:, 1]

    valid = np.isfinite(oof)
    if valid.sum() < 20 or len(np.unique(y[valid])) < 2:
        return oof, float("nan")
    return oof, float(average_precision_score(y[valid], oof[valid]))


def evaluate_reference(rid: str, gids: list[str], force: bool = False) -> tuple[list[dict], list[dict]]:
    ref = resolve_reference(rid)
    n_nodes = ref["n_family_nodes"]
    evidence_dir = ref["evidence_dir"]
    if not evidence_dir.exists():
        raise FileNotFoundError(f"missing evidence directory for {rid}: {evidence_dir}")
    if not ref["anchor_mapping"].exists():
        raise FileNotFoundError(f"missing anchor mapping for {rid}: {ref['anchor_mapping']}")

    pred_dir = P06_PRED / rid
    pred_dir.mkdir(parents=True, exist_ok=True)
    partitions = read_partitions(ref["anchor_mapping"], n_nodes)

    print(f"[{rid}] loading {n_nodes} nodes from {evidence_dir}", flush=True)
    X = load_matrix(gids, evidence_dir, n_nodes)
    gid_index = {g: i for i, g in enumerate(gids)}

    metric_rows: list[dict] = []
    wide_rows: list[dict] = []
    oof_files = sorted(OOF_DIR.glob("*.npz"))

    for fi, path in enumerate(oof_files, 1):
        drug = path.stem
        out_npz = pred_dir / f"{drug}.npz"
        if out_npz.exists() and not force:
            try:
                with np.load(out_npz, allow_pickle=True) as d:
                    aps = {fs: float(d[f"ap_{fs}"]) for fs in FEATURE_SETS}
                    n = int(d["n"])
                    n_pos = int(d["n_pos"])
                for fs in FEATURE_SETS:
                    metric_rows.append({
                        "reference_id": rid, "feature_set": fs, "drug": drug,
                        "n": n, "n_pos": n_pos, "auprc": aps[fs],
                    })
                total_gain = aps["all"] - aps["P"]
                shell_gain = aps["PS"] - aps["P"]
                wide_rows.append({
                    "reference_id": rid, "drug": drug, "n": n, "n_pos": n_pos,
                    "ap_P": aps["P"], "ap_PS": aps["PS"], "ap_all": aps["all"],
                    "shell_gain": shell_gain,
                    "cloud_gain": aps["all"] - aps["PS"],
                    "total_gain_vs_P": total_gain,
                    "shell_share_of_P_to_all": (
                        shell_gain / total_gain if total_gain > 0 else np.nan),
                })
                continue
            except Exception:
                pass

        with np.load(path, allow_pickle=True) as d:
            task_gids = [str(x) for x in d["gids"]]
            y = d["y"].astype(int)
            fold = d["fold"].astype(int)
        idx = np.array([gid_index[g] for g in task_gids], dtype=int)

        t0 = time.time()
        outputs = {}
        aps = {}
        for fs in FEATURE_SETS:
            oof, ap = fit_oof(X, idx, y, fold, partitions[fs])
            outputs[fs] = oof
            aps[fs] = ap

        valid = np.isfinite(outputs["all"])
        n = int(valid.sum())
        n_pos = int(y[valid].sum())
        np.savez_compressed(
            out_npz,
            drug=drug,
            gids=np.asarray(task_gids),
            y=y,
            fold=fold,
            oof_P=outputs["P"],
            oof_PS=outputs["PS"],
            oof_all=outputs["all"],
            ap_P=aps["P"],
            ap_PS=aps["PS"],
            ap_all=aps["all"],
            # Compatibility with P0-5-style readers.
            oof=outputs["all"],
            ap=aps["all"],
            n=n,
            n_pos=n_pos,
            reference_id=rid,
            k=ref["k"],
        )

        total_gain = aps["all"] - aps["P"]
        shell_gain = aps["PS"] - aps["P"]
        for fs in FEATURE_SETS:
            metric_rows.append({
                "reference_id": rid, "feature_set": fs, "drug": drug,
                "n": n, "n_pos": n_pos, "auprc": aps[fs],
            })
        wide_rows.append({
            "reference_id": rid, "drug": drug, "n": n, "n_pos": n_pos,
            "ap_P": aps["P"], "ap_PS": aps["PS"], "ap_all": aps["all"],
            "shell_gain": shell_gain,
            "cloud_gain": aps["all"] - aps["PS"],
            "total_gain_vs_P": total_gain,
            "shell_share_of_P_to_all": (
                shell_gain / total_gain if total_gain > 0 else np.nan),
        })
        print(
            f"[{rid}] {fi}/{len(oof_files)} {drug}: "
            f"P={aps['P']:.4f} PS={aps['PS']:.4f} all={aps['all']:.4f} "
            f"({time.time()-t0:.1f}s)",
            flush=True,
        )

    return metric_rows, wide_rows


def summarize(metric_df: pd.DataFrame, wide_df: pd.DataFrame,
              rids: list[str], baseline_ids: list[str]) -> dict:
    per_reference = {}
    for rid, sub in metric_df.groupby("reference_id"):
        per_reference[rid] = {
            "n_tasks": int(sub[sub.feature_set == "all"].shape[0]),
            "macro_auprc": {
                fs: float(sub.loc[sub.feature_set == fs, "auprc"].mean())
                for fs in FEATURE_SETS
            },
        }
        w = wide_df[wide_df.reference_id == rid]
        valid_share = w.shell_share_of_P_to_all.replace(
            [np.inf, -np.inf], np.nan).dropna()
        macro = per_reference[rid]["macro_auprc"]
        total = macro["all"] - macro["P"]
        shell = macro["PS"] - macro["P"]
        cloud = macro["all"] - macro["PS"]
        per_reference[rid]["macro_ordered_attribution"] = {
            "shell_gain": shell,
            "cloud_gain": cloud,
            "total_gain_P_to_all": total,
            "shell_share": shell / total if total > 0 else None,
            "cloud_share": cloud / total if total > 0 else None,
        }
        per_reference[rid]["per_drug_shell_share_median"] = (
            float(valid_share.median()) if len(valid_share) else None)
        per_reference[rid]["per_drug_shell_share_iqr"] = (
            [float(valid_share.quantile(0.25)), float(valid_share.quantile(0.75))]
            if len(valid_share) else None)

    random_rids = [
        rid for rid in rids
        if not rid.startswith("greedy_") and rid in per_reference
    ]
    spread = {}
    if random_rids:
        vals = {
            fs: np.array([per_reference[rid]["macro_auprc"][fs] for rid in random_rids])
            for fs in FEATURE_SETS
        }
        shares = np.array([
            per_reference[rid]["macro_ordered_attribution"]["shell_share"]
            for rid in random_rids
            if per_reference[rid]["macro_ordered_attribution"]["shell_share"] is not None
        ])
        for fs, arr in vals.items():
            spread[fs] = {
                "mean": float(arr.mean()),
                "sd_sample": float(arr.std(ddof=1)) if arr.size > 1 else None,
                "min": float(arr.min()),
                "max": float(arr.max()),
                "range": [float(arr.min()), float(arr.max())],
                "values": [float(x) for x in arr],
            }
        if shares.size:
            spread["shell_share"] = {
                "mean": float(shares.mean()),
                "sd_sample": float(shares.std(ddof=1)) if shares.size > 1 else None,
                "min": float(shares.min()),
                "max": float(shares.max()),
                "range": [float(shares.min()), float(shares.max())],
                "values": [float(x) for x in shares],
            }

    paired = []
    for base in baseline_ids:
        if base not in per_reference:
            continue
        base_w = wide_df[wide_df.reference_id == base].set_index("drug")
        for rid in random_rids:
            w = wide_df[wide_df.reference_id == rid].set_index("drug")
            common = w.index.intersection(base_w.index)
            for fs_col, label in [("ap_all", "all"), ("ap_PS", "PS"), ("ap_P", "P")]:
                delta = (w.loc[common, fs_col] - base_w.loc[common, fs_col]).to_numpy()
                paired.append({
                    "reference_id": rid,
                    "baseline_id": base,
                    "feature_set": label,
                    "n_drugs": int(len(common)),
                    "mean_delta": float(delta.mean()),
                    "median_delta": float(np.median(delta)),
                    "n_positive": int((delta > 0).sum()),
                    "n_negative": int((delta < 0).sum()),
                })

    return {
        "model": {
            "C": 1.0, "class_weight": "balanced", "max_iter": 2000,
            "solver": "lbfgs", "random_state": SEED,
            "folds": "frozen wp16_stats folds",
        },
        "feature_order": "persistent -> persistent+shell -> all",
        "n_random_replicates": len(random_rids),
        "per_reference": per_reference,
        "random_reference_spread": spread,
        "paired_to_baselines": paired,
        "interpretation": (
            "Across-replicate SD/range quantifies reference-construction "
            "variability. It is not a strain/drug bootstrap CI and n_replicates "
            "is small. Greedy k308 uses the legacy read simulation and therefore "
            "retains the P0-5 simulation-batch caveat."
        ),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--rids", nargs="*", help="Reference IDs; default: design r*.")
    ap.add_argument("--baselines", nargs="*", default=["greedy_k40", "greedy_k308"])
    ap.add_argument("--force", action="store_true")
    ap.add_argument(
        "--from-parts", action="store_true",
        help="Merge completed parts/*.csv instead of loading matrices and NPZ checkpoints.",
    )
    args = ap.parse_args()

    design_path = P06 / "p0_6_design.json"
    if args.rids:
        rids = args.rids
    else:
        design = json.loads(design_path.read_text(encoding="utf-8"))
        rids = sorted(design["replicates"])
    all_ids = list(dict.fromkeys(rids + args.baselines))

    if args.from_parts:
        parts_dir = P06 / "parts"
        metric_files = sorted(parts_dir.glob("*_task_metrics_long.csv"))
        wide_files = sorted(parts_dir.glob("*_drug_cumulative_wide.csv"))
        if not metric_files or not wide_files:
            raise FileNotFoundError(f"No P0-6 worker CSV parts found under {parts_dir}")
        metric_df = pd.concat((pd.read_csv(p) for p in metric_files), ignore_index=True)
        wide_df = pd.concat((pd.read_csv(p) for p in wide_files), ignore_index=True)
        missing = sorted(set(all_ids) - set(metric_df.reference_id.unique()))
        if missing:
            raise ValueError(f"Missing completed reference parts: {missing}")
    else:
        gids = cohort_gids()
        metric_rows: list[dict] = []
        wide_rows: list[dict] = []
        for rid in all_ids:
            m, w = evaluate_reference(rid, gids, args.force)
            metric_rows.extend(m)
            wide_rows.extend(w)

        metric_df = pd.DataFrame(metric_rows)
        wide_df = pd.DataFrame(wide_rows)
    save_csv(
        P06 / "p0_6_task_metrics_long.csv",
        ["reference_id", "feature_set", "drug", "n", "n_pos", "auprc"],
        metric_df.to_dict("records"),
    )
    save_csv(
        P06 / "p0_6_drug_cumulative_wide.csv",
        ["reference_id", "drug", "n", "n_pos", "ap_P", "ap_PS", "ap_all",
         "shell_gain", "cloud_gain", "total_gain_vs_P",
         "shell_share_of_P_to_all"],
        wide_df.to_dict("records"),
    )

    summary = summarize(metric_df, wide_df, rids, args.baselines)
    atomic_json(P06 / "p0_6_summary.json", summary)
    print(json.dumps(summary["random_reference_spread"], indent=2), flush=True)
    print(f"wrote {P06 / 'p0_6_summary.json'}", flush=True)


if __name__ == "__main__":
    main()
