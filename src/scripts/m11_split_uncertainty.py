"""M11: include fold-splitting and hyperparameter uncertainty in intervals.

On the fixed 2,000-isolate downsampled cohort we (1) repeat grouped 5-fold CV
across seven split seeds for graph and linear probes, reporting the between-seed
standard deviation that fixed-prediction bootstrap intervals miss, and (2) run
nested CV whose inner loop selects the regularisation strength, comparing it
with the fixed-regularisation probe.
"""
import csv
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from joblib import Parallel, delayed
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score
from sklearn.model_selection import StratifiedGroupKFold

sys.path.insert(0, Path(__file__).resolve().parent)
from _paths import ROOT

BASE = ROOT
OUT = BASE / "data" / "05_results" / "wp9_robust"
N_NODES = 22319
SEEDS = [20261218, 7, 77, 101, 202, 303, 404]
SUBSET = ["ampicillin", "ciprofloxacin", "gentamicin", "ceftazidime",
          "tetracycline", "trimethoprim", "imipenem", "meropenem"]
N_SUB = 2000
C_GRID = [0.1, 1.0, 10.0]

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


def fixed_cv(X, y, gv, seed, C=1.0):
    splits = list(StratifiedGroupKFold(
        n_splits=5, shuffle=True, random_state=seed).split(
        np.arange(len(y)), y, gv))
    oof = np.zeros(len(y))
    for tr, te in splits:
        clf = LogisticRegression(max_iter=1000, class_weight="balanced", C=C)
        clf.fit(X[tr], y[tr])
        oof[te] = clf.predict_proba(X[te])[:, 1]
    return float(average_precision_score(y, oof))


def nested_cv(X, y, gv, seed):
    outer = list(StratifiedGroupKFold(
        n_splits=5, shuffle=True, random_state=seed).split(
        np.arange(len(y)), y, gv))
    oof = np.zeros(len(y))
    for tr, te in outer:
        inner = list(StratifiedGroupKFold(
            n_splits=3, shuffle=True, random_state=seed + 1).split(
            np.arange(len(y[tr])), y[tr], gv[tr]))
        best_c, best_score = C_GRID[0], -1
        for C in C_GRID:
            inner_ap = []
            for itr, ite in inner:
                clf = LogisticRegression(max_iter=1000,
                                         class_weight="balanced", C=C)
                clf.fit(X[tr][itr], y[tr][itr])
                p = clf.predict_proba(X[tr][ite])[:, 1]
                inner_ap.append(average_precision_score(y[tr][ite], p))
            score = np.mean(inner_ap)
            if score > best_score:
                best_c, best_score = C, score
        clf = LogisticRegression(max_iter=1000, class_weight="balanced",
                                 C=best_c)
        clf.fit(X[tr], y[tr])
        oof[te] = clf.predict_proba(X[te])[:, 1]
    return float(average_precision_score(y, oof))


def task_data(ab):
    yall = np.array([pheno[g][ab].strip() for g in gids])
    valid = np.isin(yall, ["0", "1"])
    return valid, yall[valid].astype(int), groups[valid]


N_JOBS = 8
per_seed = {"graph": [], "linear": []}
nested = {"graph": [], "linear": [], "seed_run": SEEDS[0]}
for si, seed in enumerate(SEEDS):
    t0 = time.time()
    data = [task_data(ab) for ab in SUBSET]
    gvals = Parallel(n_jobs=N_JOBS)(
        delayed(fixed_cv)(Sg[v], y, gv, seed) for v, y, gv in data)
    lvals = Parallel(n_jobs=N_JOBS)(
        delayed(fixed_cv)(Sl[v], y, gv, seed) for v, y, gv in data)
    per_seed["graph"].append(float(np.mean(gvals)))
    per_seed["linear"].append(float(np.mean(lvals)))
    # nested CV only on the first seed as a representative check
    if si == 0:
        gnest = Parallel(n_jobs=N_JOBS)(
            delayed(nested_cv)(Sg[v], y, gv, seed) for v, y, gv in data)
        lnest = Parallel(n_jobs=N_JOBS)(
            delayed(nested_cv)(Sl[v], y, gv, seed) for v, y, gv in data)
        nested["graph"].append(float(np.mean(gnest)))
        nested["linear"].append(float(np.mean(lnest)))
        print(f"seed {seed}: graph {per_seed['graph'][-1]:.4f} "
              f"linear {per_seed['linear'][-1]:.4f} nested g "
              f"{nested['graph'][-1]:.4f} ({time.time()-t0:.0f}s)", flush=True)
    else:
        print(f"seed {seed}: graph {per_seed['graph'][-1]:.4f} "
              f"linear {per_seed['linear'][-1]:.4f} "
              f"({time.time()-t0:.0f}s)", flush=True)


def stats(v):
    return {"mean": float(np.mean(v)), "between_seed_sd": float(np.std(v)),
            "min": float(np.min(v)), "max": float(np.max(v))}


out = {
    "n_seeds": len(SEEDS), "seeds": SEEDS,
    "fixed_cv_macro_ap": {"graph": stats(per_seed["graph"]),
                          "linear": stats(per_seed["linear"])},
    "nested_cv_macro_ap": {"graph": nested["graph"][0],
                           "linear": nested["linear"][0],
                           "note": "representative nested CV on the first seed"},
    "graph_minus_linear_per_seed": [g - l for g, l in
                                    zip(per_seed["graph"], per_seed["linear"])],
    "raw_per_seed": per_seed, "raw_nested": nested,
}
with open(OUT / "m11_split_uncertainty.json", "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps({k: v for k, v in out.items()
                  if k.startswith("fixed") or k.startswith("nested")}, indent=1))
print("wrote", OUT / "m11_split_uncertainty.json")
