#!/usr/bin/env python3
"""图 vs 线性节点证据预测真实 AST 表型：分层 5 折交叉验证对照。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

from pathlib import Path

import numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (average_precision_score, f1_score,
                             precision_score, recall_score, roc_auc_score)
from sklearn.model_selection import StratifiedKFold

G = _ROOT
OUT = G / "data/05_results/wp3_ast"
OUT.mkdir(parents=True, exist_ok=True)

d = np.load(G / "data/04_external/bvbrc/ast_features.npz", allow_pickle=True)
ABS = list(d["abs_names"])
Y = d["Y"]
VIEWS = {
    "graph_presence": d["Xg_pres"],
    "graph_support": d["Xg_sup"],
    "linear_presence": d["Xl_pres"],
    "linear_support": d["Xl_sup"],
}
MODELS = {
    "logreg": lambda: LogisticRegression(max_iter=2000, class_weight="balanced", C=1.0),
    "rf": lambda: RandomForestClassifier(n_estimators=400, class_weight="balanced",
                                         n_jobs=4, random_state=20261218),
}
skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=20261218)

rows = []
for j, ab in enumerate(ABS):
    y = Y[:, j]
    valid = ~np.isnan(y)
    yv = y[valid].astype(int)
    for vname, X in VIEWS.items():
        Xv = X[valid]
        for mname, mk in MODELS.items():
            oof = np.zeros(len(yv))
            for tr, te in skf.split(Xv, yv):
                clf = mk()
                clf.fit(Xv[tr], yv[tr])
                oof[te] = clf.predict_proba(Xv[te])[:, 1]
            pred = (oof >= 0.5).astype(int)
            rows.append({
                "antibiotic": ab, "view": vname, "model": mname,
                "n": len(yv), "n_R": int(yv.sum()),
                "auroc": roc_auc_score(yv, oof),
                "auprc": average_precision_score(yv, oof),
                "f1": f1_score(yv, pred),
                "recall_R": recall_score(yv, pred),
                "precision_R": precision_score(yv, pred, zero_division=0),
            })

import csv
with open(OUT / "ast_graph_vs_linear.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

# 打印主对照：logreg + presence
print("=== LogisticRegression, presence features (OOF 5-fold) ===")
print(f"{'antibiotic':28s} {'view':16s} {'AUROC':>6s} {'AUPRC':>6s} {'F1':>6s} {'recall':>6s}")
for ab in ABS:
    for v in ["graph_presence", "linear_presence"]:
        r = next(x for x in rows if x["antibiotic"] == ab and x["view"] == v and x["model"] == "logreg")
        print(f"{ab:28s} {v:16s} {r['auroc']:.3f} {r['auprc']:.3f} {r['f1']:.3f} {r['recall_R']:.3f}")
    print()

print("=== RandomForest, presence features ===")
for ab in ABS:
    line = f"{ab:28s} "
    for v in ["graph_presence", "linear_presence"]:
        r = next(x for x in rows if x["antibiotic"] == ab and x["view"] == v and x["model"] == "rf")
        line += f"{v[:5]} AUC={r['auroc']:.3f} AUPRC={r['auprc']:.3f}  "
    print(line)
