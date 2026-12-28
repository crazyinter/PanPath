#!/usr/bin/env python3
"""WP9 实验1：降采样队列（2000 株）上的多种子分组 CV，验证图 vs 线性优势与胜场的划分稳定性。
稀疏 CSR + liblinear，无监督特征精简（出现≥2 次），逐抗生素输出。"""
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
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold

BASE = _ROOT
OUT = BASE / "data/05_results/wp9_robust"
OUT.mkdir(parents=True, exist_ok=True)
N_NODES = 22319
SEEDS = [20261218, 7, 77]
SUBSET = ["ampicillin", "ciprofloxacin", "gentamicin", "ceftazidime",
          "tetracycline", "trimethoprim", "imipenem", "meropenem"]
N_SUB = 2000

with open(BASE / "data/04_external/bvbrc/full_cohort.csv") as fh:
    all_gids = [r["genome_id"] for r in csv.DictReader(fh)]
rng0 = np.random.default_rng(20261219)
gids = list(rng0.choice(np.array(all_gids), N_SUB, replace=False))
pheno = {}
with open(BASE / "data/04_external/bvbrc/phenotype_matrix.csv") as fh:
    reader = csv.DictReader(fh)
    for r in reader:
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
# 无监督精简：保留在子队列出现≥2 次的节点
keep_feat = (Xg.sum(0) >= 2) | (Xl.sum(0) >= 2)
Sg, Sl = csr_matrix(Xg[:, keep_feat]), csr_matrix(Xl[:, keep_feat])
print(f"evidence loaded, features kept {int(keep_feat.sum())}", flush=True)

groups = np.array([st_map.get(g, "NA") if st_map.get(g, "NA") != "NA" else f"NA_{g}"
                   for g in gids])

summary = []
for seed in SEEDS:
    sgkf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=seed)
    per_ab = {}
    t0 = time.time()
    for ab in SUBSET:
        ta = time.time()
        yall = np.array([pheno[g][ab].strip() for g in gids])
        valid = np.isin(yall, ["0", "1"])
        yv = yall[valid].astype(int)
        gv = groups[valid]
        scores = {}
        for vname, X in (("graph", Sg[valid]), ("linear", Sl[valid])):
            oof = np.zeros(len(yv))
            for tr, te in sgkf.split(X, yv, gv):
                clf = LogisticRegression(solver="liblinear", max_iter=500,
                                         class_weight="balanced", C=1.0)
                clf.fit(X[tr], yv[tr])
                oof[te] = clf.predict_proba(X[te])[:, 1]
            scores[vname] = (roc_auc_score(yv, oof), average_precision_score(yv, oof))
        per_ab[ab] = scores
        print(f"  seed {seed} {ab}: g {scores['graph'][1]:.3f} "
              f"l {scores['linear'][1]:.3f} ({time.time()-ta:.1f}s)", flush=True)
    g_pr = np.mean([per_ab[ab]["graph"][1] for ab in SUBSET])
    l_pr = np.mean([per_ab[ab]["linear"][1] for ab in SUBSET])
    deltas = [per_ab[ab]["graph"][1]-per_ab[ab]["linear"][1] for ab in SUBSET]
    wins = sum(d > 0 for d in deltas)
    summary.append({"seed": seed, "subset": SUBSET, "n_genomes": N_SUB,
                    "graph_AUPRC": round(g_pr, 4), "linear_AUPRC": round(l_pr, 4),
                    "wins": wins, "delta_min": round(min(deltas), 4),
                    "delta_mean": round(np.mean(deltas), 4)})
    print(f"seed {seed}: graph {g_pr:.4f} linear {l_pr:.4f} wins {wins}/{len(SUBSET)} "
          f"({time.time()-t0:.0f}s)", flush=True)

json.dump(summary, open(OUT / "multiseed_cv.json", "w"), indent=2)
print("SD graph AUPRC:", round(float(np.std([s["graph_AUPRC"] for s in summary])), 5))
