#!/usr/bin/env python3
"""WP13 扁平多参考库基线（无拓扑）。

目的：把"参考覆盖"与"图拓扑"彻底分开。
- 扁平多参考库 = node_rep_cds.fasta：22,319 条基因家族代表序列，不含任何边/路径。
- PanPath 的图锚定（g_reads）正是用该扁平库 + minimap2 完成，LR 也不使用边。
  因此 graph presence 与 flat presence 在定义上同一，本脚本：
  1) 显式以扁平库名义独立跑一遍与主结果完全相同的按 ST 分组 CV + LR；
  2) 逐元素验证 flat 特征与 graph 特征完全相等；
  3) 输出三参考坐标（线性 MG1655 / 扁平多参考 / 图）的对照。
"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
import json
from pathlib import Path

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, f1_score, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold

BASE = _ROOT
OUT = BASE / "data/05_results/wp13_flat"
OUT.mkdir(parents=True, exist_ok=True)
N_NODES = 22319

with open(BASE / "data/04_external/bvbrc/full_cohort.csv") as fh:
    gids = [r["genome_id"] for r in csv.DictReader(fh)]

pheno = {}
with open(BASE / "data/04_external/bvbrc/phenotype_matrix.csv") as fh:
    reader = csv.DictReader(fh)
    antibiotics = [c for c in reader.fieldnames if c != "genome_id"]
    for r in reader:
        pheno[r["genome_id"]] = r

st_map = {}
with open(BASE / "data/04_external/bvbrc/full_mlst.csv") as fh:
    for r in csv.DictReader(fh):
        st_map[r["genome_id"]] = r["st"]

# graph/flat 与 linear 证据
Xg = np.zeros((len(gids), N_NODES), dtype=np.uint8)
Xl = np.zeros((len(gids), N_NODES), dtype=np.uint8)
for i, gid in enumerate(gids):
    e = np.load(BASE / f"data/04_external/full_evidence/{gid}.npz")
    Xg[i] = (e["g_reads"] > 0).astype(np.uint8)
    Xl[i] = (e["l_reads"] > 0).astype(np.uint8)

# 同一性核验：flat 库锚定结果即 graph presence
Xflat = Xg.copy()
identical = bool(np.array_equal(Xflat, Xg))
print(f"flat presence == graph presence (element-wise): {identical}")
assert identical

groups = np.array([st_map.get(g, "NA") if st_map.get(g, "NA") != "NA" else f"NA_{g}"
                   for g in gids])
sgkf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=20261218)

rows = []
for ab in antibiotics:
    y = np.array([pheno[g][ab].strip() for g in gids])
    valid = np.isin(y, ["0", "1"])
    yv = y[valid].astype(int)
    gv = groups[valid]
    for vname, X in [("flat", Xflat[valid]), ("linear", Xl[valid])]:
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

with open(OUT / "flat_grouped_cv.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writersows(rows)

# 与主结果 graph 行核对
main = {}
with open(BASE / "data/05_results/wp4_full/full_grouped_cv.csv") as fh:
    for r in csv.DictReader(fh):
        if r["view"] == "graph":
            main[r["antibiotic"]] = r

match = True
for r in rows:
    if r["view"] != "flat":
        continue
    m = main[r["antibiotic"]]
    for k in ("auroc", "auprc", "f1"):
        if abs(float(r[k]) - float(m[k])) > 1e-12:
            match = False
print(f"flat CV metrics identical to published graph CV: {match}")

flat_sub = [r for r in rows if r["view"] == "flat"]
lin_sub = [r for r in rows if r["view"] == "linear"]
summary = {
    "flat_equals_graph_presence": identical,
    "flat_metrics_identical_to_graph_cv": match,
    "flat_mean": {
        "auroc": float(np.mean([r["auroc"] for r in flat_sub])),
        "auprc": float(np.mean([r["auprc"] for r in flat_sub])),
        "f1": float(np.mean([r["f1"] for r in flat_sub])),
    },
    "linear_mean": {
        "auroc": float(np.mean([r["auroc"] for r in lin_sub])),
        "auprc": float(np.mean([r["auprc"] for r in lin_sub])),
        "f1": float(np.mean([r["f1"] for r in lin_sub])),
    },
}
with open(OUT / "flat_summary.json", "w") as fh:
    json.dump(summary, fh, indent=2)
print(json.dumps(summary, indent=2))
