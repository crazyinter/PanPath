#!/usr/bin/env python3
"""WP5: gyrA/parC/parE 点突变与环丙沙星表型的关联及预测力。"""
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
from sklearn.metrics import roc_auc_score, average_precision_score, confusion_matrix

G = _ROOT
MUTCSV = (_WORK / "panpath_anchor/mutation/pilot_mutations.csv")

WILD = {"gyrA_83": "S", "gyrA_87": "D", "parC_80": "S",
        "parC_84": "E", "parE_476": "D"}
MUTCOLS = list(WILD)


def load_csv(p):
    with open(p) as fh:
        return list(csv.DictReader(fh))


mut = {r["genome_id"]: r for r in load_csv(MUTCSV)}
phen = {r["genome_id"]: r["ciprofloxacin"] for r in load_csv(
    G / "data/04_external/bvbrc/pilot_cohort.csv")}

gids = [g for g in phen if g in mut]
y = np.array([1 if phen[g] == "R" else 0 for g in gids])
print(f"n={len(gids)} R={y.sum()} S={len(y)-y.sum()}")

# 突变二值矩阵；NA 记为缺失（该位点保守处理为 0 并单独统计）
X = np.zeros((len(gids), len(MUTCOLS)))
na_mask = np.zeros((len(gids), len(MUTCOLS)), dtype=bool)
for i, g in enumerate(gids):
    for j, c in enumerate(MUTCOLS):
        aa = mut[g][c]
        if aa == "NA":
            na_mask[i, j] = True
        elif aa != WILD[c]:
            X[i, j] = 1

# 频率
print("\nmutation frequency in R vs S:")
for j, c in enumerate(MUTCOLS):
    fr = X[y == 1, j].mean(); fs = X[y == 0, j].mean()
    print(f"  {c:10s} R={fr:.3f}  S={fs:.3f}")

# 经典规则：gyrA 任一突变 => R
gyrA_any = (X[:, 0] == 1) | (X[:, 1] == 1)
tn, fp, fn, tp = confusion_matrix(y, gyrA_any.astype(int)).ravel()
print(f"\nrule(gyrA mut=>R): acc={(gyrA_any==y).mean():.3f} "
      f"TP={tp} FP={fp} FN={fn} TN={tn} "
      f"precision={tp/max(tp+fp,1):.3f} recall={tp/max(tp+fn,1):.3f}")

# 突变计数特征
n_mut = X.sum(1)
Xlog = np.column_stack([X, n_mut])
rng = np.random.default_rng(20261218)
aucs, aps = [], []
for fold in range(5):
    idx = rng.permutation(len(y))
    cuts = np.array_split(idx, 5)
    te = cuts[fold]; tr = np.concatenate([cuts[k] for k in range(5) if k != fold])
    clf = LogisticRegression(max_iter=1000).fit(Xlog[tr], y[tr])
    p = clf.predict_proba(Xlog[te])[:, 1]
    aucs.append(roc_auc_score(y[te], p)); aps.append(average_precision_score(y[te], p))
print(f"\nmutation logreg random5fold: AUROC={np.mean(aucs):.3f} AUPRC={np.mean(aps):.3f}")

# 保存突变特征供融合
np.savez(str(_WORK / "panpath_anchor/mutation/pilot_mut_features.npz"),
         gids=np.array(gids), X=X, y=y, cols=np.array(MUTCOLS))
print("\nsaved mutation features")
