#!/usr/bin/env python3
"""WP5.2 全量：突变 vs 图 vs 机制优先融合，环丙沙星分组CV。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
from pathlib import Path
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.metrics import roc_auc_score, average_precision_score, f1_score

BASE = _ROOT
OUT = BASE / "data/05_results/wp5_mutation"; OUT.mkdir(parents=True, exist_ok=True)
N_NODES = 22319
WILD = {"gyrA_83": "S", "gyrA_87": "D", "parC_80": "S",
        "parC_84": "E", "parE_476": "D"}
MUTCOLS = list(WILD)

# 队列与表型
gids = [r["genome_id"] for r in
        csv.DictReader(open(BASE / "data/04_external/bvbrc/full_cohort.csv"))]
phen_rows = {r["genome_id"]: r for r in
             csv.DictReader(open(BASE / "data/04_external/bvbrc/phenotype_matrix.csv"))}
pheno = {g: phen_rows[g]["ciprofloxacin"].strip() for g in gids if g in phen_rows}
st = {r["genome_id"]: r["st"] for r in
       csv.DictReader(open(BASE / "data/04_external/bvbrc/full_mlst.csv"))}

# 突变矩阵
mutrows = {r["genome_id"]: r for r in
           csv.DictReader(open(OUT / "full_mutations.csv"))}
Xmut = np.zeros((len(gids), len(MUTCOLS)))
for i, g in enumerate(gids):
    mr = mutrows.get(g)
    for j, c in enumerate(MUTCOLS):
        if mr and mr[c] not in ("NA", WILD[c]):
            Xmut[i, j] = 1

# 图 presence
Gpres = np.zeros((len(gids), N_NODES))
for i, g in enumerate(gids):
    ef = BASE / f"data/04_external/full_evidence/{g}.npz"
    if ef.exists():
        Gpres[i] = (np.load(ef)["g_reads"] > 0)

# 仅保留有环丙沙星标签的株（1=R, 0=S, 空=NA）
y = np.array([int(pheno[g]) if g in pheno and pheno[g] in ("0", "1") else -1
              for g in gids])
keep = y >= 0
y = y[keep]; Xmut = Xmut[keep]; Gpres = Gpres[keep]
groups = np.array([st.get(g, f"NA_{g}") for g, k in zip(gids, keep) if k])
print(f"n={len(y)} R={y.sum()} S={len(y)-y.sum()}")
sgkf = StratifiedGroupKFold(5, shuffle=True, random_state=20261218)


def run(builder):
    oof = np.zeros(len(y))
    for tr, te in sgkf.split(np.zeros(len(y)), y, groups):
        Xtr, Xte = builder(tr, te)
        clf = LogisticRegression(max_iter=2000, class_weight="balanced").fit(Xtr, y[tr])
        oof[te] = clf.predict_proba(Xte)[:, 1]
    return (roc_auc_score(y, oof), average_precision_score(y, oof),
            f1_score(y, (oof >= 0.5).astype(int)))


def graph_b(tr, te):
    return Gpres[tr], Gpres[te]


def mut_b(tr, te):
    return Xmut[tr], Xmut[te]


def fused_b(tr, te):
    K = 100
    corr = np.array([abs(np.corrcoef(Gpres[tr, j], y[tr])[0, 1])
                     if Gpres[tr, j].std() > 0 else 0 for j in range(N_NODES)])
    sel = np.argsort(corr)[-K:]
    return (np.hstack([Xmut[tr], Gpres[np.ix_(tr, sel)]]),
            np.hstack([Xmut[te], Gpres[np.ix_(te, sel)]]))


res = []
for name, b in [("graph", graph_b), ("mutation", mut_b),
                 ("mechanism_first_fusion", fused_b)]:
    a, p, f = run(b)
    res.append({"features": name, "n": len(y), "n_R": int(y.sum()),
                "AUROC": round(a, 4), "AUPRC": round(p, 4), "F1": round(f, 4)})
    print(f"{name:24s} AUROC={a:.3f} AUPRC={p:.3f} F1={f:.3f}")

with open(OUT / "wp5_full_fusion.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(res[0])); w.writeheader(); w.writerows(res)
