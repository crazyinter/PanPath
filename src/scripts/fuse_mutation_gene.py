#!/usr/bin/env python3
"""WP5.2: 突变特征与图/线性基因级证据融合，环丙沙星预测。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable project root ---

import csv
from pathlib import Path
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score, average_precision_score

G = _ROOT
PILOT = (_WORK / "panpath_anchor/pilot")
RES = G / "data/05_results/wp5_mutation"
RES.mkdir(parents=True, exist_ok=True)

mf = np.load(str(_WORK / "panpath_anchor/mutation/pilot_mut_features.npz"),
             allow_pickle=True)
gids = list(mf["gids"]); Xmut = mf["X"]; y = mf["y"]
n, nnodes = len(gids), 22319

Gpres = np.zeros((n, nnodes), dtype=np.int8)
Lpres = np.zeros((n, nnodes), dtype=np.int8)
for i, g in enumerate(gids):
    gm = np.load(PILOT / g / "node_evidence_minimap.npz")
    Gpres[i] = (gm["node_reads"] > 0).astype(np.int8)
    lm = np.load(PILOT / g / "node_evidence_linear.npz")
    Lpres[i] = (lm["node_reads"] > 0).astype(np.int8)

st = {}
with open(G / "data/04_external/bvbrc/pilot_mlst.csv") as fh:
    for r in csv.DictReader(fh):
        st[r["genome_id"]] = r["st"]
groups = np.array([st.get(g, "NA") for g in gids])

configs = {
    "graph": Gpres,
    "linear": Lpres,
    "mutation": Xmut,
    "graph+mutation": np.hstack([Gpres, Xmut]),
    "linear+mutation": np.hstack([Lpres, Xmut]),
}


def cv_eval(X, split_idx):
    aucs, aps = [], []
    for tr, te in split_idx:
        clf = LogisticRegression(max_iter=2000, C=1.0).fit(X[tr], y[tr])
        p = clf.predict_proba(X[te])[:, 1]
        aucs.append(roc_auc_score(y[te], p))
        aps.append(average_precision_score(y[te], p))
    return np.mean(aucs), np.mean(aps)


rng = np.random.default_rng(20261218)
perm = rng.permutation(n)
random_split = [(np.concatenate([perm[s] for s in np.array_split(perm, 5)[:k]] +
                                [perm[s] for s in np.array_split(perm, 5)[k+1:]]),
                 perm[s]) for k, s in enumerate(np.array_split(np.arange(n), 5))]
random_split = []
cuts = np.array_split(perm, 5)
for k in range(5):
    te = cuts[k]; tr = np.concatenate([cuts[j] for j in range(5) if j != k])
    random_split.append((tr, te))
group_split = list(GroupKFold(5).split(np.zeros(n), y, groups))

rows = []
for name, X in configs.items():
    ra, rp = cv_eval(np.asarray(X, float), random_split)
    ga, gp = cv_eval(np.asarray(X, float), group_split)
    rows.append({"features": name, "random_AUROC": round(ra, 4),
                 "random_AUPRC": round(rp, 4),
                 "grouped_AUROC": round(ga, 4), "grouped_AUPRC": round(gp, 4)})
    print(f"{name:16s} random {ra:.3f}/{rp:.3f}  grouped {ga:.3f}/{gp:.3f}")

with open(RES / "wp5_fusion_cv.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader()
    w.writerows(rows)
print("\nsaved", RES / "wp5_fusion_cv.csv")
