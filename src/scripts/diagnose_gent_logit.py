#!/usr/bin/env python3
"""分解纯培养样本庆大logit的正负贡献，定位高维抵消。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
from pathlib import Path
import numpy as np
from sklearn.linear_model import LogisticRegression

P = _ROOT
with open(P / "data/04_external/bvbrc/full_cohort.csv") as fh:
    gids = [r["genome_id"] for r in csv.DictReader(fh)]
pheno = {}
with open(P / "data/04_external/bvbrc/phenotype_matrix.csv") as fh:
    for r in csv.DictReader(fh):
        pheno[r["genome_id"]] = r
Xg = np.zeros((len(gids), 22319), dtype=np.uint8)
for i, g in enumerate(gids):
    Xg[i] = (np.load(P / f"data/04_external/full_evidence/{g}.npz")["g_reads"] > 0)
y = np.array([pheno[g]["gentamicin"] for g in gids])
valid = np.isin(y, ["0", "1"]); yv = y[valid].astype(int)
clf = LogisticRegression(max_iter=2000, class_weight="balanced").fit(Xg[valid], yv)

x = (np.load(P / "data/04_external/mock_evidence/ecoli_1.npz")["g_reads"] > 0).astype(int)
contrib = clf.coef_[0] * x
pos = contrib[contrib > 0].sum(); neg = contrib[contrib < 0].sum()
logit = clf.intercept_[0] + pos + neg
print(f"命中节点{x.sum()}: 正贡献={pos:.2f} 负贡献={neg:.2f} intercept={clf.intercept_[0]:.2f}")
print(f"logit={logit:.2f} p={1/(1+np.exp(-logit)):.3f}")
top_pos = np.argsort(contrib)[-6:][::-1]; top_neg = np.argsort(contrib)[:6]
print("最大正贡献节点:", [(i, round(contrib[i],2)) for i in top_pos])
print("最大负贡献节点:", [(i, round(contrib[i],2)) for i in top_neg])
# 对照：全量队列里真实庆大R株的logit分布
probs_all = clf.predict_proba(Xg[valid])[:, 1]
print("\n全量真实庆大R株预测中位概率:", np.median(probs_all[yv==1]),
      " S株:", np.median(probs_all[yv==0]))
