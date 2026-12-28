#!/usr/bin/env python3
"""Train/evaluate fixed presence models on truly rebuilt P0-5 references.

For every budget k this uses the newly mapped node-presence matrix and the exact
frozen five folds from ``wp16_stats/frozen_oof``.  The k=308 endpoint reuses the
original full-depth wgsim evidence.  Outputs are isolate-level OOF predictions,
per-task AP and a paired budget summary.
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
from scipy.sparse import csr_matrix
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score

from p0_common import OOF_DIR, ROOT, atomic_json, log, save_csv

P05 = ROOT / "data/05_results/wp24_p0_controls/p0_5_budget_rebuild"
EVID_NEW = P05 / "evidence"
PRED_ROOT = P05 / "predictions"
ANCHOR_ROOT = P05 / "anchors"
OLD_EVID = ROOT / "data/04_external/full_evidence"
OLD_ANCHOR = ROOT / "data/03_processed/anchor_308"
COHORT = ROOT / "data/04_external/bvbrc/full_cohort.csv"
SEED = 20261226


def cohort_gids() -> list[str]:
    with COHORT.open(encoding="utf-8") as fh:
        return [r["genome_id"] for r in csv.DictReader(fh)]


def load_matrix(gids: list[str], evidence_dir: Path, n_nodes: int,
                key: str = "g_reads") -> csr_matrix:
    rows, cols, data = [], [], []
    missing = []
    for i, gid in enumerate(gids):
        path = evidence_dir / f"{gid}.npz"
        if not path.exists():
            missing.append(gid)
            continue
        with np.load(path, allow_pickle=True) as d:
            counts = d[key]
            idx = np.flatnonzero(counts > 0)
            rows.append(np.full(idx.size, i, dtype=np.int32))
            cols.append(idx.astype(np.int32))
            data.append(np.ones(idx.size, dtype=np.uint8))
    if missing:
        raise FileNotFoundError(f"{len(missing)} missing evidence in {evidence_dir}; "
                                f"first={missing[:5]}")
    return csr_matrix(
        (np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))),
        shape=(len(gids), n_nodes), dtype=np.uint8,
    )


def partition_counts(k: int | str) -> dict:
    if str(k) == "308":
        mapping = OLD_ANCHOR / "anchor_mapping.csv.gz"
    else:
        mapping = ANCHOR_ROOT / f"k{k}" / "anchor_mapping.csv.gz"
    counts: dict[str, set] = {}
    with gzip.open(mapping, "rt") as fh:
        for r in csv.DictReader(fh):
            counts.setdefault(r["partition"], set()).add(int(r["node"]))
    return {p: len(nodes) for p, nodes in sorted(counts.items())}


def n_nodes_for(k: int | str) -> int:
    if str(k) == "308":
        return 22319
    info = json.loads((P05 / f"reference_k{k}.json").read_text(encoding="utf-8"))
    return int(info["n_family_nodes"])


def evaluate_budget(k: int | str, gids: list[str], force: bool = False) -> pd.DataFrame:
    pred_dir = PRED_ROOT / f"k{k}"
    pred_dir.mkdir(parents=True, exist_ok=True)
    n_nodes = n_nodes_for(k)
    evidence_dir = OLD_EVID if str(k) == "308" else EVID_NEW / f"k{k}"
    log(f"loading k={k} matrix from {evidence_dir}", "p0_5_train")
    X = load_matrix(gids, evidence_dir, n_nodes)
    gid_index = {g: i for i, g in enumerate(gids)}

    rows = []
    oof_files = sorted(OOF_DIR.glob("*.npz"))
    for fi, path in enumerate(oof_files, 1):
        drug = path.stem
        out_npz = pred_dir / f"{drug}.npz"
        if out_npz.exists() and not force:
            with np.load(out_npz, allow_pickle=True) as d:
                ap = float(d["ap"])
                n = int(d["n"])
                n_pos = int(d["n_pos"])
            rows.append({"k": k, "drug": drug, "n": n, "n_pos": n_pos, "auprc": ap})
            continue

        with np.load(path, allow_pickle=True) as d:
            task_gids = [str(x) for x in d["gids"]]
            y = d["y"].astype(int)
            fold = d["fold"].astype(int)
        idx = np.array([gid_index[g] for g in task_gids], dtype=int)
        oof = np.full(len(y), np.nan, dtype=np.float64)
        t0 = time.time()
        for f in np.unique(fold):
            tr = fold != f
            te = fold == f
            if len(np.unique(y[tr])) < 2 or len(np.unique(y[te])) < 2:
                continue
            clf = LogisticRegression(
                C=1.0, class_weight="balanced", max_iter=2000,
                solver="lbfgs", random_state=SEED,
            )
            clf.fit(X[idx[tr]], y[tr])
            oof[te] = clf.predict_proba(X[idx[te]])[:, 1]

        valid = np.isfinite(oof)
        if valid.sum() < 20 or len(np.unique(y[valid])) < 2:
            log(f"skip {drug}: insufficient evaluable predictions", "p0_5_train")
            continue
        ap = float(average_precision_score(y[valid], oof[valid]))
        np.savez_compressed(
            out_npz, drug=drug, gids=np.array(task_gids), y=y, fold=fold,
            oof=oof, ap=ap, n=int(valid.sum()), n_pos=int(y[valid].sum()),
        )
        rows.append({"k": k, "drug": drug, "n": int(valid.sum()),
                     "n_pos": int(y[valid].sum()), "auprc": ap})
        log(f"k={k} {fi}/{len(oof_files)} {drug}: AP={ap:.6f} "
            f"({time.time()-t0:.1f}s)", "p0_5_train")

    df = pd.DataFrame(rows)
    df.to_csv(P05 / f"p0_5_task_metrics_k{k}.csv", index=False)
    return df


def paired_bootstrap_drugs(merged: pd.DataFrame, a: str, b: str,
                           n_boot: int = 10000) -> dict:
    rng = np.random.default_rng(SEED + 50 + int(str(a).replace("308", "308")))
    da = merged[f"auprc_k{a}"].to_numpy()
    db = merged[f"auprc_k{b}"].to_numpy()
    delta = da - db
    means = []
    for _ in range(n_boot):
        ix = rng.integers(0, len(delta), len(delta))
        means.append(delta[ix].mean())
    return {
        "comparison": f"k{a}-k{b}",
        "n_drugs": int(len(delta)),
        "mean_a": float(da.mean()),
        "mean_b": float(db.mean()),
        "mean_delta": float(delta.mean()),
        "median_delta": float(np.median(delta)),
        "bootstrap_ci95_mean": [float(np.quantile(means, 0.025)),
                                float(np.quantile(means, 0.975))],
        "n_positive_delta": int((delta > 0).sum()),
        "n_negative_delta": int((delta < 0).sum()),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ks", nargs="+", default=["40", "308"])
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    gids = cohort_gids()
    frames = []
    construction = {}
    for k in args.ks:
        kk = str(k)
        if kk != "308" and not (EVID_NEW / f"k{kk}").exists():
            raise FileNotFoundError(f"no mapped evidence for k={kk}")
        frames.append(evaluate_budget(kk, gids, args.force))
        construction[kk] = {
            "n_family_nodes": n_nodes_for(kk),
            "partitions": partition_counts(kk),
        }

    all_df = pd.concat(frames, ignore_index=True)
    save_csv(P05 / "p0_5_task_metrics_long.csv",
             ["k", "drug", "n", "n_pos", "auprc"],
             all_df.to_dict("records"))

    wide = None
    for k in args.ks:
        kk = str(k)
        sub = all_df[all_df.k.astype(str) == kk][["drug", "auprc", "n", "n_pos"]]
        sub = sub.rename(columns={
            "auprc": f"auprc_k{kk}", "n": f"n_k{kk}", "n_pos": f"n_pos_k{kk}"})
        wide = sub if wide is None else wide.merge(sub, on="drug", how="inner")
    if wide is not None:
        for k in args.ks:
            kk = str(k)
            if f"auprc_k{kk}" in wide:
                wide[f"delta_vs_k308_k{kk}"] = (
                    wide[f"auprc_k{kk}"] - wide["auprc_k308"]
                    if "auprc_k308" in wide else np.nan)
        wide.to_csv(P05 / "p0_5_paired_task_metrics.csv", index=False)

    summary = {
        "budgets": {},
        "construction": construction,
        "paired_drug_bootstrap": [],
        "note": "Fixed presence-based logistic models and frozen folds; k=308 "
                "uses the original read simulation. New budget mappings use "
                "deterministic per-isolate seeds and 300,000 pairs.",
    }
    for k in args.ks:
        kk = str(k)
        vals = all_df[all_df.k.astype(str) == kk]["auprc"]
        summary["budgets"][kk] = {
            "n_tasks": int(vals.size),
            "macro_auprc_mean": float(vals.mean()),
            "macro_auprc_median": float(vals.median()),
        }
    if wide is not None and "308" in args.ks:
        for k in args.ks:
            if str(k) != "308":
                summary["paired_drug_bootstrap"].append(
                    paired_bootstrap_drugs(wide, str(k), "308"))
    atomic_json(P05 / "p0_5_summary.json", summary)
    log(json.dumps(summary, indent=2), "p0_5_train")


if __name__ == "__main__":
    main()
