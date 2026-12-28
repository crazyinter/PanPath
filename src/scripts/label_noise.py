#!/usr/bin/env python3
"""WP10 #7: label-noise robustness on the graph phenotype task.

2000-genome subset, graph-node presence, 8 antibiotics, grouped 5-fold CV.
Training labels are flipped at rates 0/5/10/20/30%; test labels stay clean.
Three noise seeds per rate. Reports AUPRC/AUROC mean +/- std.
"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold

BASE = _ROOT
OUT = BASE / "data/05_results/wp10_extension"
N_NODES = 22319
SUBSET = ["ampicillin", "ciprofloxacin", "gentamicin", "ceftazidime",
          "tetracycline", "trimethoprim", "imipenem", "meropenem"]
N_SUB = 2000
RATES = [0.0, 0.05, 0.10, 0.20, 0.30]
NOISE_SEEDS = [101, 202, 303]


def main():
    with open(BASE / "data/04_external/bvbrc/full_cohort.csv") as fh:
        all_gids = [r["genome_id"] for r in csv.DictReader(fh)]
    gids = list(np.random.default_rng(20261219).choice(
        np.array(all_gids), N_SUB, replace=False))
    pheno = {}
    with open(BASE / "data/04_external/bvbrc/phenotype_matrix.csv") as fh:
        for r in csv.DictReader(fh):
            pheno[r["genome_id"]] = r
    st_map = {}
    with open(BASE / "data/04_external/bvbrc/full_mlst.csv") as fh:
        for r in csv.DictReader(fh):
            st_map[r["genome_id"]] = r["st"]

    Xg = np.zeros((N_SUB, N_NODES), np.uint8)
    for i, gid in enumerate(gids):
        e = np.load(BASE / f"data/04_external/full_evidence/{gid}.npz")
        Xg[i] = (e["g_reads"] > 0).astype(np.uint8)
    groups = np.array([st_map.get(g, "NA") if st_map.get(g, "NA") != "NA"
                       else f"NA_{g}" for g in gids])
    sgkf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=20261218)

    results = {}
    for rate in RATES:
        seed_metrics = []
        for nseed in NOISE_SEEDS:
            rng = np.random.default_rng(nseed)
            per_ab = []
            for ab in SUBSET:
                yall = np.array([pheno[g][ab].strip() for g in gids])
                valid = np.isin(yall, ["0", "1"])
                yv = yall[valid].astype(int)
                gv = groups[valid]
                Sg = csr_matrix(Xg[valid])
                oof = np.zeros(len(yv))
                for tr, te in sgkf.split(np.arange(len(yv)), yv, gv):
                    ytr = yv[tr].copy()
                    if rate > 0:
                        n_flip = int(round(rate * len(tr)))
                        flip_idx = rng.choice(tr, n_flip, replace=False)
                        ytr[np.isin(tr, flip_idx)] = 1 - ytr[np.isin(tr, flip_idx)]
                    clf = LogisticRegression(solver="liblinear", max_iter=500,
                                             class_weight="balanced", C=1.0)
                    clf.fit(Sg[tr], ytr)
                    oof[te] = clf.predict_proba(Sg[te])[:, 1]
                per_ab.append({
                    "auprc": average_precision_score(yv, oof),
                    "auroc": roc_auc_score(yv, oof)})
            seed_metrics.append({
                "mean_auprc": float(np.mean([x["auprc"] for x in per_ab])),
                "mean_auroc": float(np.mean([x["auroc"] for x in per_ab]))})
        results[f"{rate:.2f}"] = {
            "mean_auprc": float(np.mean([x["mean_auprc"] for x in seed_metrics])),
            "sd_auprc": float(np.std([x["mean_auprc"] for x in seed_metrics])),
            "mean_auroc": float(np.mean([x["mean_auroc"] for x in seed_metrics])),
        }
        print(f"rate={rate:.2f} AUPRC={results[f'{rate:.2f}']['mean_auprc']:.4f} "
              f"±{results[f'{rate:.2f}']['sd_auprc']:.4f}", flush=True)

    json.dump(results, open(OUT / "label_noise.json", "w"), indent=2)


if __name__ == "__main__":
    main()
