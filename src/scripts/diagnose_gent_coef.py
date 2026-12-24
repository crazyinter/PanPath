#!/usr/bin/env python3
"""检查庆大相关节点与标签的列联表及logreg系数。"""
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
valid = np.isin(y, ["0", "1"]); yv = y[valid].astype(int); Xv = Xg[valid]
clf = LogisticRegression(max_iter=2000, class_weight="balanced").fit(Xv, yv)

for node in [13262, 15125]:
    pres = Xv[:, node]
    r_rate = yv[pres > 0].mean() if pres.sum() else 0
    print(f"node {node}: 出现{pres.sum()}株, 其中庆大R比例={r_rate:.3f}, "
          f"模型系数={clf.coef_[0][node]:.3f}")
print(f"intercept={clf.intercept_[0]:.3f}")
# 目标株样式的预测
style = np.zeros(22319); style[13262] = 1; style[15125] = 1
print("仅这两个节点的预测概率:", clf.predict_proba(style.reshape(1, -1))[0, 1])
