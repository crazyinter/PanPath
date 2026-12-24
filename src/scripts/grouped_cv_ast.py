#!/usr/bin/env python3
"""按 Achtman ST 分组的交叉验证，与随机分层 CV 对照，量化近缘泄漏。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
from pathlib import Path

import numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, f1_score, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold

G = _ROOT
OUT = G / "data/05_results/wp3_ast"

d = np.load(G / "data/04_external/bvbrc/ast_features.npz", allow_pickle=True)
ABS = list(d["abs_names"])
Y = d["Y"]
VIEWS = {"graph": d["Xg_pres"], "linear": d["Xl_pres"]}

# 读 ST 分组
st_map = {}
with open(G / "data/04_external/bvbrc/pilot_mlst.csv") as fh:
    for r in csv.DictReader(fh):
        st_map[r["genome_id"]] = r["st"]
gids = list(d["gids"])
groups = np.array([st_map[g] if st_map[g] != "NA" else f"NA_{g}" for g in gids])

mk = lambda: LogisticRegression(max_iter=2000, class_weight="balanced", C=1.0)
sgkf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=20261218)
skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=20261218)

rows = []
for j, ab in enumerate(ABS):
    y = Y[:, j]
    valid = ~np.isnan(y)
    yv = y[valid].astype(int)
    gv = groups[valid]
    for vname, X in VIEWS.items():
        Xv = X[valid]
        for cv_name, splitter in [("random", skf), ("grouped_ST", sgkf)]:
            oof = np.zeros(len(yv))
            for tr, te in splitter.split(Xv, yv, gv):
                clf = mk()
                clf.fit(Xv[tr], yv[tr])
                oof[te] = clf.predict_proba(Xv[te])[:, 1]
            rows.append({
                "antibiotic": ab, "view": vname, "cv": cv_name,
                "auroc": roc_auc_score(yv, oof),
                "auprc": average_precision_score(yv, oof),
                "f1": f1_score(yv, (oof >= 0.5).astype(int)),
            })

with open(OUT / "ast_grouped_vs_random_cv.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

print(f"{'antibiotic':28s} {'view':7s} | random AUROC/AUPRC | grouped AUROC/AUPRC |  drop")
for ab in ABS:
    for v in ["graph", "linear"]:
        rr = next(x for x in rows if x["antibiotic"] == ab and x["view"] == v and x["cv"] == "random")
        gg = next(x for x in rows if x["antibiotic"] == ab and x["view"] == v and x["cv"] == "grouped_ST")
        drop = rr["auprc"] - gg["auprc"]
        print(f"{ab:28s} {v:7s} | {rr['auroc']:.3f} / {rr['auprc']:.3f}     | {gg['auroc']:.3f} / {gg['auprc']:.3f}      | {drop:.3f}")
    print()

# 分组 CV 下图 vs 线性的平均优势
g_auc = np.mean([x["auroc"] for x in rows if x["cv"] == "grouped_ST" and x["view"] == "graph"])
l_auc = np.mean([x["auroc"] for x in rows if x["cv"] == "grouped_ST" and x["view"] == "linear"])
g_prc = np.mean([x["auprc"] for x in rows if x["cv"] == "grouped_ST" and x["view"] == "graph"])
l_prc = np.mean([x["auprc"] for x in rows if x["cv"] == "grouped_ST" and x["view"] == "linear"])
print(f"grouped-CV mean: graph AUROC {g_auc:.3f} vs linear {l_auc:.3f} (delta {g_auc-l_auc:+.3f})")
print(f"grouped-CV mean: graph AUPRC {g_prc:.3f} vs linear {l_prc:.3f} (delta {g_prc-l_prc:+.3f})")
