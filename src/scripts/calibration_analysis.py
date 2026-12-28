#!/usr/bin/env python3
"""WP10 #2: probability calibration on the 2000-genome subset, 8 antibiotics.

Within each grouped-CV fold:
- base LR fit on the training fold -> raw probabilities on test fold
- CalibratedClassifierCV (nested cv=5, sigmoid/isotonic) -> calibrated probs
Collect OOF probabilities and report:
- reliability curve coordinates
- ECE (10 equal-width bins)
- Brier score
- discrimination (AUROC/AUPRC), confirming calibration does not reduce it
"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
import json
import time
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from sklearn.calibration import CalibratedClassifierCV, calibration_curve
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (average_precision_score, brier_score_loss,
                             roc_auc_score)
from sklearn.model_selection import StratifiedGroupKFold

BASE = _ROOT
OUT = BASE / "data/05_results/wp10_extension"
OUT.mkdir(parents=True, exist_ok=True)
N_NODES = 22319
SUBSET = ["ampicillin", "ciprofloxacin", "gentamicin", "ceftazidime",
          "tetracycline", "trimethoprim", "imipenem", "meropenem"]
N_SUB = 2000
N_BINS = 10


def ece_score(y, p, n_bins=N_BINS):
    edges = np.linspace(0.0, 1.0, n_bins + 1)
    total = len(y)
    ece = 0.0
    for b in range(n_bins):
        m = (p > edges[b]) & (p <= edges[b + 1]) if b > 0 else (p >= edges[b]) & (p <= edges[b + 1])
        if m.sum() == 0:
            continue
        acc = y[m].mean()
        conf = p[m].mean()
        ece += (m.sum() / total) * abs(acc - conf)
    return float(ece)


def base_clf():
    return LogisticRegression(solver="liblinear", max_iter=500,
                              class_weight="balanced", C=1.0)


def main():
    with open(BASE / "data/04_external/bvbrc/full_cohort.csv") as fh:
        all_gids = [r["genome_id"] for r in csv.DictReader(fh)]
    rng0 = np.random.default_rng(20261219)
    gids = list(rng0.choice(np.array(all_gids), N_SUB, replace=False))
    pheno = {}
    with open(BASE / "data/04_external/bvbrc/phenotype_matrix.csv") as fh:
        for r in csv.DictReader(fh):
            pheno[r["genome_id"]] = r
    st_map = {}
    with open(BASE / "data/04_external/bvbrc/full_mlst.csv") as fh:
        for r in csv.DictReader(fh):
            st_map[r["genome_id"]] = r["st"]

    Xg = np.zeros((N_SUB, N_NODES), np.uint8)
    Xl = np.zeros((N_SUB, N_NODES), np.uint8)
    for i, gid in enumerate(gids):
        e = np.load(BASE / f"data/04_external/full_evidence/{gid}.npz")
        Xg[i] = (e["g_reads"] > 0).astype(np.uint8)
        Xl[i] = (e["l_reads"] > 0).astype(np.uint8)
    keep = (Xg.sum(0) >= 2) | (Xl.sum(0) >= 2)
    Sg, Sl = csr_matrix(Xg[:, keep]), csr_matrix(Xl[:, keep])
    groups = np.array([st_map.get(g, "NA") if st_map.get(g, "NA") != "NA"
                       else f"NA_{g}" for g in gids])
    print(f"loaded {N_SUB} genomes, {int(keep.sum())} features", flush=True)

    sgkf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=20261218)
    results = {}
    pooled = {}  # view -> method -> (y, p) pooled across antibiotics
    for ab in SUBSET:
        t0 = time.time()
        yall = np.array([pheno[g][ab].strip() for g in gids])
        valid = np.isin(yall, ["0", "1"])
        yv = yall[valid].astype(int)
        gv = groups[valid]
        ab_res = {}
        for vname, X in (("graph", Sg[valid]), ("linear", Sl[valid])):
            oof = {"raw": np.zeros(len(yv)),
                   "platt": np.zeros(len(yv)),
                   "isotonic": np.zeros(len(yv))}
            for tr, te in sgkf.split(X, yv, gv):
                base = base_clf()
                base.fit(X[tr], yv[tr])
                oof["raw"][te] = base.predict_proba(X[te])[:, 1]
                for method in ("sigmoid", "isotonic"):
                    cal = CalibratedClassifierCV(base_clf(), cv=5, method=method)
                    cal.fit(X[tr], yv[tr])
                    key = "platt" if method == "sigmoid" else "isotonic"
                    oof[key][te] = cal.predict_proba(X[te])[:, 1]
            method_res = {}
            for mname, p in oof.items():
                frac_pos, mean_pred = calibration_curve(
                    yv, p, n_bins=N_BINS, strategy="uniform")
                method_res[mname] = {
                    "ECE": ece_score(yv, p),
                    "brier": float(brier_score_loss(yv, p)),
                    "auroc": float(roc_auc_score(yv, p)),
                    "auprc": float(average_precision_score(yv, p)),
                    "reliability_frac_pos": frac_pos.tolist(),
                    "reliability_mean_pred": mean_pred.tolist(),
                }
                pooled.setdefault(vname, {}).setdefault(
                    mname, []).append((yv.copy(), p.copy()))
            ab_res[vname] = method_res
        results[ab] = ab_res
        print(f"{ab}: graph raw ECE {ab_res['graph']['raw']['ECE']:.3f} "
              f"isotonic ECE {ab_res['graph']['isotonic']['ECE']:.3f} "
              f"({time.time()-t0:.0f}s)", flush=True)

    # pooled calibration across all 8 antibiotics (graph view, all methods)
    pooled_summary = {}
    for vname, methods in pooled.items():
        pooled_summary[vname] = {}
        for mname, parts in methods.items():
            y = np.concatenate([a for a, _ in parts])
            p = np.concatenate([b for _, b in parts])
            frac_pos, mean_pred = calibration_curve(
                y, p, n_bins=N_BINS, strategy="uniform")
            pooled_summary[vname][mname] = {
                "ECE": ece_score(y, p),
                "brier": float(brier_score_loss(y, p)),
                "reliability_frac_pos": frac_pos.tolist(),
                "reliability_mean_pred": mean_pred.tolist(),
                "n": int(len(y)),
            }

    json.dump({"per_antibiotic": results, "pooled": pooled_summary},
              open(OUT / "calibration_analysis.json", "w"), indent=2)
    print("\nPooled graph ECE:",
          {m: round(v["ECE"], 4) for m, v in pooled_summary["graph"].items()})
    print("Pooled graph Brier:",
          {m: round(v["brier"], 4) for m, v in pooled_summary["graph"].items()})


if __name__ == "__main__":
    main()
