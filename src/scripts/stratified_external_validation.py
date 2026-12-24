#!/usr/bin/env python3
"""WP14 分层外部验证：按物种与 ST 重叠重新评估 Liverpool。

四个分层：
- ecoli_same_st：大肠杆菌且 ST 在 BV-BRC 训练集出现过（克隆背景非新）；
- ecoli_novel_st：大肠杆菌且 ST 未在训练集出现（真正的新克隆）；
- ecoli_unknown_st：大肠杆菌但 MLST 未判出 ST；
- non_ecoli：其他肠杆菌目物种。
对 8 个 disk 抗生素、图/线性两视图分别报告 n、R 数与性能。
"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    average_precision_score,
    balanced_accuracy_score,
    f1_score,
    roc_auc_score,
)

BASE = _ROOT
OUT = BASE / "data/05_results/wp14_st"
N_NODES = 22319
TARGET_ABS = [
    "amoxicillin/clavulanic acid",
    "ampicillin",
    "cefoxitin",
    "ciprofloxacin",
    "ertapenem",
    "gentamicin",
    "meropenem",
    "piperacillin/tazobactam",
]
STRATA = ["same_st", "novel_st", "unknown_st"]

with open(OUT / "liverpool_strata.json") as fh:
    strata = json.load(fh)

with open(BASE / "data/04_external/bvbrc/full_cohort.csv") as fh:
    train_gids = [r["genome_id"] for r in csv.DictReader(fh)]
pheno = {}
with open(BASE / "data/04_external/bvbrc/phenotype_matrix.csv") as fh:
    reader = csv.DictReader(fh)
    for r in reader:
        pheno[r["genome_id"]] = r

Xg_tr = np.zeros((len(train_gids), N_NODES), dtype=np.uint8)
Xl_tr = np.zeros((len(train_gids), N_NODES), dtype=np.uint8)
for i, gid in enumerate(train_gids):
    e = np.load(BASE / f"data/04_external/full_evidence/{gid}.npz")
    Xg_tr[i] = (e["g_reads"] > 0).astype(np.uint8)
    Xl_tr[i] = (e["l_reads"] > 0).astype(np.uint8)
print("training evidence loaded", flush=True)

liv = pd.read_csv(BASE / "data/06_external/liverpool/meta_data_bv_brc_format.txt", sep="\t")
disk = liv[liv.laboratory_typing_method == "Disk diffusion"].copy()
disk["ab_key"] = disk.antibiotic.str.lower()
disk = disk[disk.ab_key.isin(TARGET_ABS)]

# 缓存外部证据
ext_cache = {}
def ext_features(gids, key):
    X = np.zeros((len(gids), N_NODES), dtype=np.uint8)
    for i, gid in enumerate(gids):
        if gid not in ext_cache:
            ep = BASE / f"data/06_external/liverpool/evidence/{gid}.npz"
            ext_cache[gid] = np.load(ep)
        X[i] = (ext_cache[gid][key] > 0).astype(np.uint8)
    return X

def safe(metric_fn, y, p):
    if len(np.unique(y)) < 2:
        return np.nan
    return metric_fn(y, p)

rows = []
for ab in TARGET_ABS:
    ytr = np.array([pheno[g][ab].strip() for g in train_gids])
    valid = np.isin(ytr, ["0", "1"])
    ytr_v = ytr[valid].astype(int)
    models = {}
    for vname, X in [("graph", Xg_tr[valid]), ("linear", Xl_tr[valid])]:
        clf = LogisticRegression(max_iter=2000, class_weight="balanced", C=1.0)
        clf.fit(X, ytr_v)
        models[vname] = clf

    sub = disk[disk.ab_key == ab].set_index("genome_id")
    by_stratum = defaultdict(list)
    for gid, r in sub.iterrows():
        ph = r.resistant_phenotype.strip()
        if ph in ("R", "S") and gid in strata:
            by_stratum[strata[gid]].append((gid, 1 if ph == "R" else 0))

    for vname in ["graph", "linear"]:
        key = "g_reads" if vname == "graph" else "l_reads"
        for sname in STRATA:
            items = by_stratum.get(sname, [])
            if not items:
                continue
            gids = [x[0] for x in items]
            y = np.array([x[1] for x in items])
            X = ext_features(gids, key)
            probs = models[vname].predict_proba(X)[:, 1]
            preds = (probs >= 0.5).astype(int)
            rows.append({
                "antibiotic": ab, "view": vname, "stratum": sname,
                "n": len(y), "n_R": int(y.sum()), "n_S": int((y == 0).sum()),
                "auroc": safe(roc_auc_score, y, probs),
                "auprc": safe(average_precision_score, y, probs),
                "balanced_accuracy": safe(balanced_accuracy_score, y, preds),
                "f1": safe(f1_score, y, preds),
            })
    print(f"done {ab}", flush=True)

res = pd.DataFrame(rows)
res.to_csv(OUT / "stratified_external_validation.csv", index=False)

# 汇总：分层 × 视图（跨抗生素，忽略单类NaN）
pivot = res.groupby(["stratum", "view"]).agg(
    n_total=("n", "sum"),
    mean_auroc=("auroc", "mean"),
    mean_auprc=("auprc", "mean"),
    mean_balacc=("balanced_accuracy", "mean"),
).reset_index()
pivot.to_csv(OUT / "stratified_summary.csv", index=False)
print("\n", pivot.to_string(index=False))
