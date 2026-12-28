#!/usr/bin/env python3
"""稀疏 LR 单次 fit 速度基准。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
import time
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from sklearn.linear_model import LogisticRegression

BASE = _ROOT
with open(BASE / "data/04_external/bvbrc/full_cohort.csv") as fh:
    gids = [r["genome_id"] for r in csv.DictReader(fh)]
N_NODES = 22319
rows, cols = [], []
t0 = time.time()
for i, gid in enumerate(gids):
    e = np.load(BASE / f"data/04_external/full_evidence/{gid}.npz")
    gn = np.flatnonzero(e["g_reads"] > 0)
    rows.extend([i] * len(gn)); cols.extend(gn.tolist())
X = csr_matrix((np.ones(len(rows), dtype=np.uint8),
                (np.array(rows), np.array(cols))),
               shape=(len(gids), N_NODES))
print(f"稀疏矩阵构建 {time.time()-t0:.1f}s，非零 {X.nnz}")

pheno = {}
with open(BASE / "data/04_external/bvbrc/phenotype_matrix.csv") as fh:
    for r in csv.DictReader(fh):
        pheno[r["genome_id"]] = r
y = np.array([pheno[g]["ciprofloxacin"].strip() for g in gids])
valid = np.isin(y, ["0", "1"])
yv = y[valid].astype(int)
Xv = X[valid]

for solver in ["liblinear", "saga"]:
    clf = LogisticRegression(solver=solver, class_weight="balanced", C=1.0,
                             max_iter=500)
    t1 = time.time()
    clf.fit(Xv, yv)
    print(f"{solver}: fit {time.time()-t1:.2f}s")
