#!/usr/bin/env python3
"""全量 9412 株、33 抗生素：图 vs 线性，按 ST 分组 5 折 CV。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
from pathlib import Path

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, f1_score, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold

BASE = _ROOT
OUT = BASE / "data/05_results/wp4_full"
OUT.mkdir(parents=True, exist_ok=True)
N_NODES = 22319

# 队列
with open(BASE / "data/04_external/bvbrc/full_cohort.csv") as fh:
    gids = [r["genome_id"] for r in csv.DictReader(fh)]

# 标签矩阵
pheno = {}
with open(BASE / "data/04_external/bvbrc/phenotype_matrix.csv") as fh:
    reader = csv.DictReader(fh)
    antibiotics = [c for c in reader.fieldnames if c != "genome_id"]
    for r in reader:
        pheno[r["genome_id"]] = r

# 分组
st_map = {}
with open(BASE / "data/04_external/bvbrc/full_mlst.csv") as fh:
    for r in csv.DictReader(fh):
        st_map[r["genome_id"]] = r["st"]

# 加载证据
Xg = np.zeros((len(gids), N_NODES), dtype=np.uint8)
Xl = np.zeros((len(gids), N_NODES), dtype=np.uint8)
missing = []
for i, gid in enumerate(gids):
    ef = BASE / f"data/04_external/full_evidence/{gid}.npz"
    if not ef.exists():
        missing.append(gid)
        continue
    e = np.load(ef)
    Xg[i] = (e["g_reads"] > 0).astype(np.uint8)
    Xl[i] = (e["l_reads"] > 0).astype(np.uint8)
print(f"loaded {len(gids)} evidence, missing={len(missing)}")

groups = np.array([st_map.get(g, "NA") if st_map.get(g, "NA") != "NA" else f"NA_{g}"
                   for g in gids])
sgkf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=20261218)

rows = []
for ab in antibiotics:
    y = np.array([pheno[g][ab].strip() for g in gids])
    valid = np.isin(y, ["0", "1"])
    yv = y[valid].astype(int)
    gv = groups[valid]
    for vname, X in [("graph", Xg[valid]), ("linear", Xl[valid])]:
        oof = np.zeros(len(yv))
        for tr, te in sgkf.split(X, yv, gv):
            clf = LogisticRegression(max_iter=2000, class_weight="balanced", C=1.0)
            clf.fit(X[tr], yv[tr])
            oof[te] = clf.predict_proba(X[te])[:, 1]
        rows.append({
            "antibiotic": ab, "view": vname, "n": len(yv), "n_R": int(yv.sum()),
            "auroc": roc_auc_score(yv, oof),
            "auprc": average_precision_score(yv, oof),
            "f1": f1_score(yv, (oof >= 0.5).astype(int)),
        })

with open(OUT / "full_grouped_cv.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)

for v in ["graph", "linear"]:
    sub = [r for r in rows if r["view"] == v]
    print(f"\n{v}: mean AUROC={np.mean([r['auroc'] for r in sub]):.3f} "
          f"AUPRC={np.mean([r['auprc'] for r in sub]):.3f}")

# 配对差值
deltas = []
for ab in antibiotics:
    g = next(r for r in rows if r["antibiotic"] == ab and r["view"] == "graph")
    l = next(r for r in rows if r["antibiotic"] == ab and r["view"] == "linear")
    deltas.append(g["auprc"] - l["auprc"])
print(f"\npaired AUPRC delta (graph-linear): mean={np.mean(deltas):+.3f} "
 f"wins={sum(d>0 for d in deltas)}/{len(deltas)}")
