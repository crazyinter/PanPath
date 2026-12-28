#!/usr/bin/env python3
"""验证同一株在30万reads(训练深度) vs 500万reads(mock深度)下的庆大预测差异。"""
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

# 该株的全量证据（30万reads）
idx = gids.index("562.100023")
p30 = clf.predict_proba(Xg[idx].reshape(1, -1))[0, 1]
n30 = Xg[idx].sum()
# mock 高深度证据
x5m = (np.load(P / "data/04_external/mock_evidence/ecoli_1.npz")["g_reads"] > 0).astype(int)
p5m = clf.predict_proba(x5m.reshape(1, -1))[0, 1]
print(f"30万reads: 命中{n30}节点, 庆大p={p30:.4f}")
print(f"500万reads: 命中{x5m.sum()}节点, 庆大p={p5m:.4f}")
extra = set(np.where(x5m>0)[0]) - set(np.where(Xg[idx]>0)[0])
print(f"高深度额外命中{len(extra)}节点; 其系数和={sum(clf.coef_[0][i] for i in extra):.2f}")
