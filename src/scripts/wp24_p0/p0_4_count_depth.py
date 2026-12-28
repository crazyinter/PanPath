#!/usr/bin/env python3
"""P0-4 (fast count-level branch): matched effective mapping depth.

This does not replace raw-FASTQ downsampling and re-alignment.  It answers a
narrower, immediately reproducible question: if node-level assigned read counts
from full-depth real runs are binomially thinned to the per-isolate wgsim
assigned-count depth, do presence-model predictions and graph-linear gaps
change?

For every target drug we train the same frozen-specification sklearn models on
all internal BV-BRC genomes, then evaluate:

* full-depth real-read presence;
* 20 stochastic matched-depth thinned real-read presence replicates;
* the existing 300,000-pair wgsim simulated evidence.

Outputs are atomically checkpointed per drug and can be rerun safely.
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np
import joblib
import pandas as pd
from scipy.sparse import csr_matrix, load_npz
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    average_precision_score,
    balanced_accuracy_score,
    roc_auc_score,
)

from p0_common import (
    CACHE_DIR,
    P0_ROOT,
    atomic_json,
    load_phenotype_matrix,
    log,
    save_csv,
)

# P0_ROOT = <root>/data/05_results/wp24_p0_controls; parents[2] is project root.
ROOT = P0_ROOT.parents[2]
LIV = ROOT / "data" / "06_external" / "liverpool"
REAL_DIR = LIV / "real_evidence"
SIM_DIR = LIV / "evidence"
DEPTH_CSV = (
    ROOT / "data" / "05_results" / "wp15_real_reads" /
    "real_vs_wgsim_per_isolate.csv"
)
META = LIV / "meta_data_bv_brc_format.txt"
OUT = P0_ROOT / "p0_4_real_depth"
PRED_DIR = OUT / "predictions"
PRED_DIR.mkdir(parents=True, exist_ok=True)

TARGETS = [
    "amoxicillin/clavulanic acid",
    "ampicillin",
    "cefoxitin",
    "ciprofloxacin",
    "ertapenem",
    "gentamicin",
    "meropenem",
    "piperacillin/tazobactam",
]
N_REPLICATES = 20
N_BOOT = 1000
SEED = 20261225
KEYS = [
    "real_full_graph", "real_full_linear",
    "real_thinned_graph", "real_thinned_linear",
    "wgsim_graph", "wgsim_linear",
]


def metric_bundle(y: np.ndarray, p: np.ndarray) -> dict:
    pred = (p >= 0.5).astype(int)
    tn = int(np.sum((y == 0) & (pred == 0)))
    fp = int(np.sum((y == 0) & (pred == 1)))
    fn = int(np.sum((y == 1) & (pred == 0)))
    tp = int(np.sum((y == 1) & (pred == 1)))
    return {
        "n": int(len(y)),
        "n_R": int(y.sum()),
        "auprc": float(average_precision_score(y, p)),
        "auroc": float(roc_auc_score(y, p)) if len(np.unique(y)) == 2 else np.nan,
        "balanced_accuracy": float(balanced_accuracy_score(y, pred)),
        "sensitivity": float(tp / max(tp + fn, 1)),
        "specificity": float(tn / max(tn + fp, 1)),
        "tp": tp, "fp": fp, "tn": tn, "fn": fn,
    }


def load_external_arrays():
    depth = pd.read_csv(DEPTH_CSV)
    depth = depth.set_index("isolate")
    isolates = sorted(
        p.stem for p in REAL_DIR.glob("*.npz")
        if (SIM_DIR / p.name).exists() and p.stem in depth.index
    )

    n_nodes = 22319
    g_real = np.zeros((len(isolates), n_nodes), dtype=np.int32)
    l_real = np.zeros_like(g_real)
    g_sim = np.zeros((len(isolates), n_nodes), dtype=np.uint8)
    l_sim = np.zeros_like(g_sim)
    g_real_sum = np.zeros(len(isolates), dtype=np.int64)
    l_real_sum = np.zeros_like(g_real_sum)
    g_target_sum = np.zeros(len(isolates), dtype=np.int64)
    l_target_sum = np.zeros_like(g_real_sum)

    for i, iso in enumerate(isolates):
        r = np.load(REAL_DIR / f"{iso}.npz")
        s = np.load(SIM_DIR / f"{iso}.npz")
        gr = r["g_reads"].astype(np.int32)
        lr = r["l_reads"].astype(np.int32)
        g_real[i] = gr
        l_real[i] = lr
        g_sim[i] = (s["g_reads"] > 0).astype(np.uint8)
        l_sim[i] = (s["l_reads"] > 0).astype(np.uint8)
        g_real_sum[i] = int(gr.sum())
        l_real_sum[i] = int(lr.sum())
        g_target_sum[i] = int(depth.loc[iso, "wgsim_graph_reads"])
        l_target_sum[i] = int(s["l_reads"].sum())

    keep = (g_real_sum > 0) & (l_real_sum > 0) & (g_target_sum > 0) & (l_target_sum > 0)
    if not np.all(keep):
        dropped = [iso for iso, ok in zip(isolates, keep) if not ok]
        log(f"drop zero-depth isolates: {dropped}", "p0_4_count_depth")
        isolates = [iso for iso, ok in zip(isolates, keep) if ok]
        g_real, l_real = g_real[keep], l_real[keep]
        g_sim, l_sim = g_sim[keep], l_sim[keep]
        g_real_sum, l_real_sum = g_real_sum[keep], l_real_sum[keep]
        g_target_sum, l_target_sum = g_target_sum[keep], l_target_sum[keep]

    p_g = np.minimum(1.0, g_target_sum / g_real_sum)
    p_l = np.minimum(1.0, l_target_sum / l_real_sum)
    meta = pd.DataFrame({
        "isolate": isolates,
        "real_graph_assigned": g_real_sum,
        "target_graph_assigned": g_target_sum,
        "graph_thin_probability": p_g,
        "real_linear_assigned": l_real_sum,
        "target_linear_assigned": l_target_sum,
        "linear_thin_probability": p_l,
    })
    return {
        "isolates": isolates, "g_real": g_real, "l_real": l_real,
        "g_sim": g_sim, "l_sim": l_sim, "meta": meta,
    }


def load_labels(isolates: list[str]) -> dict[str, tuple[np.ndarray, list[str]]]:
    m = pd.read_csv(META, sep="\t")
    m = m[
        (m["laboratory_typing_method"] == "Disk diffusion") &
        (m["antibiotic"].str.lower().isin(TARGETS)) &
        (m["resistant_phenotype"].isin(["R", "S"]))
    ].copy()
    m["drug"] = m["antibiotic"].str.lower()

    out = {}
    iso_index = {x: i for i, x in enumerate(isolates)}
    for drug in TARGETS:
        sub = m[m.drug == drug]
        labels = {}
        conflicts = []
        for gid, grp in sub.groupby("genome_id"):
            vals = set(grp.resistant_phenotype)
            if len(vals) == 1:
                labels[gid] = 1 if next(iter(vals)) == "R" else 0
            elif gid in iso_index:
                conflicts.append(gid)
        ids = [x for x in isolates if x in labels]
        y = np.array([labels[x] for x in ids], dtype=int)
        out[drug] = (y, ids)
        if conflicts:
            log(f"{drug}: excluded {len(conflicts)} conflicting R/S isolates",
                "p0_4_count_depth")
    return out


def fit_internal_models(gids: list[str], drugs: list[str]):
    log("loading sparse internal presence cache", "p0_4_count_depth")
    Xg = load_npz(CACHE_DIR / "graph_presence.npz").tocsr()
    Xl = load_npz(CACHE_DIR / "linear_presence.npz").tocsr()
    _abs, pheno_gids, pheno = load_phenotype_matrix()
    pheno_index = {g: i for i, g in enumerate(pheno_gids)}
    # Cache gids are the canonical cohort order; phenotype matrix is keyed by gid.
    ymat = {}
    for drug in TARGETS:
        ys = []
        for g in gids:
            v = pheno.get(g, {}).get(drug, "")
            ys.append(int(v) if v in {"0", "1"} else -1)
        ymat[drug] = np.array(ys, dtype=int)

    models = {}
    for drug in drugs:
        valid = ymat[drug] >= 0
        if valid.sum() < 100 or len(np.unique(ymat[drug][valid])) < 2:
            log(f"skip model {drug}: insufficient labels", "p0_4_count_depth")
            continue
        t0 = time.time()
        model_dir = CACHE_DIR / "p0_4_models"
        model_dir.mkdir(parents=True, exist_ok=True)
        safe_drug = drug.replace("/", "_").replace(" ", "_")
        for view, X in [("graph", Xg), ("linear", Xl)]:
            model_path = model_dir / f"{safe_drug}__{view}.joblib"
            if model_path.exists():
                models[(drug, view)] = joblib.load(model_path)
            else:
                clf = LogisticRegression(
                    C=1.0, class_weight="balanced", max_iter=2000,
                    solver="lbfgs", random_state=20261218,
                )
                clf.fit(X[valid], ymat[drug][valid])
                joblib.dump(clf, model_path)
                models[(drug, view)] = clf
        log(f"prepared internal graph+linear models for {drug} "
            f"(n={int(valid.sum())}) in {time.time()-t0:.1f}s",
            "p0_4_count_depth")
    return models


def predict_drug(drug, y, ids, ext, models, n_replicates: int):
    iso_pos = {x: i for i, x in enumerate(ext["isolates"])}
    idx = np.array([iso_pos[x] for x in ids], dtype=int)

    out = {"isolate": np.array(ids), "y": y}
    probs = {}
    rep_aps = {}

    for view, real_key, sim_key, p_key in [
        ("graph", "g_real", "g_sim", "graph_thin_probability"),
        ("linear", "l_real", "l_sim", "linear_thin_probability"),
    ]:
        clf = models[(drug, view)]
        real_counts = ext[real_key][idx]
        sim_X = csr_matrix(ext[sim_key][idx])

        full_X = csr_matrix((real_counts > 0).astype(np.uint8))
        p_full = clf.predict_proba(full_X)[:, 1]
        probs[f"real_full_{view}"] = p_full

        p_sim = clf.predict_proba(sim_X)[:, 1]
        probs[f"wgsim_{view}"] = p_sim

        thin_p = float(ext["meta"][p_key].iloc[idx].median())
        # Per-isolate probabilities differ; expand to n x 1 for binomial.
        p_vec = ext["meta"][p_key].to_numpy()[idx][:, None]
        rep_p = np.zeros((n_replicates, len(idx)), dtype=np.float64)
        rep_ap = []
        for r in range(n_replicates):
            rng = np.random.default_rng(SEED + r * 100003 + (0 if view == "graph" else 500009))
            thinned = rng.binomial(real_counts, p_vec)
            Xt = csr_matrix((thinned > 0).astype(np.uint8))
            pr = clf.predict_proba(Xt)[:, 1]
            rep_p[r] = pr
            if len(np.unique(y)) == 2:
                rep_ap.append(average_precision_score(y, pr))
        p_thin = rep_p.mean(axis=0)
        probs[f"real_thinned_{view}"] = p_thin
        rep_aps[f"real_thinned_{view}_replicate_auprc"] = np.asarray(rep_ap)
        out[f"thin_probability_{view}"] = p_vec.ravel()

    metrics = {}
    for key in KEYS:
        if key in probs and len(np.unique(y)) == 2:
            metrics[key] = metric_bundle(y, probs[key])
    for key, vals in rep_aps.items():
        base = key.replace("_replicate_auprc", "")
        metrics[f"{base}_replicate_summary"] = {
            "replicate_auprc_mean": float(np.mean(vals)),
            "replicate_auprc_sd": float(np.std(vals, ddof=1)),
            "replicate_auprc_q025": float(np.quantile(vals, 0.025)),
            "replicate_auprc_q975": float(np.quantile(vals, 0.975)),
        }

    # Isolate bootstrap CIs and paired graph-linear differences.
    rng = np.random.default_rng(SEED + 77)
    boot = {k: [] for k in KEYS if k in probs}
    deltas = {
        "full_graph_minus_linear": [],
        "thinned_graph_minus_linear": [],
        "wgsim_graph_minus_linear": [],
        "full_minus_thinned_graph": [],
        "full_minus_thinned_linear": [],
    }
    n = len(y)
    for _ in range(N_BOOT):
        bidx = rng.integers(0, n, n)
        if len(np.unique(y[bidx])) < 2:
            continue
        aps = {}
        for k, p in probs.items():
            ap = average_precision_score(y[bidx], p[bidx])
            boot[k].append(ap)
            aps[k] = ap
        deltas["full_graph_minus_linear"].append(
            aps["real_full_graph"] - aps["real_full_linear"])
        deltas["thinned_graph_minus_linear"].append(
            aps["real_thinned_graph"] - aps["real_thinned_linear"])
        deltas["wgsim_graph_minus_linear"].append(
            aps["wgsim_graph"] - aps["wgsim_linear"])
        deltas["full_minus_thinned_graph"].append(
            aps["real_full_graph"] - aps["real_thinned_graph"])
        deltas["full_minus_thinned_linear"].append(
            aps["real_full_linear"] - aps["real_thinned_linear"])

    ci = {}
    for k, vals in boot.items():
        ci[k] = {
            "auprc": metrics.get(k, {}).get("auprc"),
            "bootstrap_ci95": [float(np.quantile(vals, 0.025)),
                               float(np.quantile(vals, 0.975))],
            "valid_bootstraps": len(vals),
        }
    for k, vals in deltas.items():
        ci[k] = {
            "mean": float(np.mean(vals)),
            "bootstrap_ci95": [float(np.quantile(vals, 0.025)),
                               float(np.quantile(vals, 0.975))],
        }

    for k, p in probs.items():
        out[f"prob_{k}"] = p
    for k, vals in rep_aps.items():
        out[k] = vals
    return metrics, ci, out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replicates", type=int, default=N_REPLICATES)
    ap.add_argument("--drugs", nargs="*", default=TARGETS)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    ext = load_external_arrays()
    ext["meta"].to_csv(OUT / "matched_depth_metadata.csv", index=False)
    labels = load_labels(ext["isolates"])

    requested = [d for d in args.drugs if d in TARGETS]

    def completed_with_replicates(drug: str) -> bool:
        if args.force:
            return False
        path = PRED_DIR / f"{drug.replace('/', '_').replace(' ', '_')}.npz"
        if not path.exists():
            return False
        try:
            with np.load(path, allow_pickle=True) as d:
                key = "real_thinned_graph_replicate_auprc"
                return key in d and int(d[key].shape[0]) == args.replicates
        except Exception:
            return False

    pending_drugs = [d for d in requested if not completed_with_replicates(d)]
    gids = json.loads((CACHE_DIR / "gids.json").read_text(encoding="utf-8"))
    models = fit_internal_models(gids, pending_drugs)

    all_metrics, all_ci, rows = {}, {}, []
    for drug in requested:
        if drug not in labels:
            continue
        y, ids = labels[drug]
        if len(ids) < 20 or len(np.unique(y)) < 2:
            log(f"skip {drug}: n={len(ids)} classes={np.unique(y).tolist()}",
                "p0_4_count_depth")
            continue
        path = PRED_DIR / f"{drug.replace('/', '_').replace(' ', '_')}.npz"
        if path.exists() and not args.force:
            with np.load(path, allow_pickle=True) as d:
                rep_key = "real_thinned_graph_replicate_auprc"
                saved_reps = int(d[rep_key].shape[0]) if rep_key in d else 0
                if saved_reps == args.replicates:
                    all_metrics[drug] = json.loads(d["metrics_json"].item())
                    all_ci[drug] = json.loads(d["bootstrap_json"].item())
                    log(f"skip completed {drug} ({saved_reps} replicates)",
                        "p0_4_count_depth")
                    continue
            log(f"recompute {drug}: saved {saved_reps} replicates, "
                f"requested {args.replicates}", "p0_4_count_depth")

        t0 = time.time()
        metrics, ci, arrays = predict_drug(
            drug, y, ids, ext, models, args.replicates)
        all_metrics[drug] = metrics
        all_ci[drug] = ci
        tmp = path.with_suffix(".tmp.npz")
        save_kwargs = {k: v for k, v in arrays.items() if isinstance(v, np.ndarray)}
        np.savez_compressed(
            tmp,
            drug=drug,
            metrics_json=json.dumps(metrics),
            bootstrap_json=json.dumps(ci),
            **save_kwargs,
        )
        tmp.replace(path)
        atomic_json(OUT / "p0_4_drug_metrics.json", all_metrics)
        atomic_json(OUT / "p0_4_bootstrap.json", all_ci)
        log(f"completed {drug} n={len(y)} in {time.time()-t0:.1f}s",
            "p0_4_count_depth")

    summary_rows = []
    for drug, metrics in all_metrics.items():
        n = metrics.get("real_full_graph", {}).get("n")
        n_r = metrics.get("real_full_graph", {}).get("n_R")
        row = {"drug": drug, "n": n, "n_R": n_r}
        for cond in KEYS:
            if cond in metrics:
                row[f"{cond}_auprc"] = metrics[cond].get("auprc")
                row[f"{cond}_auroc"] = metrics[cond].get("auroc")
                row[f"{cond}_bacc"] = metrics[cond].get("balanced_accuracy")
        summary_rows.append(row)
    if summary_rows:
        fields = ["drug", "n", "n_R"] + [
            f"{cond}_{metric}" for cond in KEYS
            for metric in ("auprc", "auroc", "bacc")
        ]
        save_csv(OUT / "p0_4_drug_summary.csv", fields, summary_rows)

    # Macro means for scalar AUPRC values.
    macro = {}
    for cond in KEYS:
        vals = [m[cond]["auprc"] for m in all_metrics.values() if cond in m]
        if vals:
            macro[cond] = {"macro_auprc_mean": float(np.mean(vals)),
                           "n_drugs": len(vals)}
    for delta in [
        "full_graph_minus_linear", "thinned_graph_minus_linear",
        "wgsim_graph_minus_linear", "full_minus_thinned_graph",
        "full_minus_thinned_linear",
    ]:
        vals = [ci[delta]["mean"] for ci in all_ci.values() if delta in ci]
        if vals:
            macro[delta] = {"macro_mean": float(np.mean(vals)), "n_drugs": len(vals)}
    atomic_json(OUT / "p0_4_macro_summary.json", macro)
    log(f"macro summary: {json.dumps(macro, indent=2)}", "p0_4_count_depth")


if __name__ == "__main__":
    main()
