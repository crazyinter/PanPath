#!/usr/bin/env python3
"""AST 图模型可解释性：top 系数节点的已知 AMR 家族富集与机制匹配。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import json
from pathlib import Path

import numpy as np
from sklearn.linear_model import LogisticRegression

G = _ROOT
OUT = G / "data/05_results/wp3_ast"

d = np.load(G / "data/04_external/bvbrc/ast_features.npz", allow_pickle=True)
ABS = list(d["abs_names"])
Y = d["Y"]
X = d["Xg_pres"]

fams = json.load(open(G / "data/03_processed/clean_labels_308/acquired_amr_families.json"))
nl = np.load(G / "data/03_processed/clean_labels_308/acquired_amr_node_labels.npy")
node_fam = {}
for i in range(nl.shape[0]):
    hit = [fams[j] for j in np.where(nl[i] > 0)[0]]
    if hit:
        node_fam[i] = hit

amr_nodes = set(node_fam.keys())
N_TOTAL, N_AMR = X.shape[1], len(amr_nodes)

report = {}
for j, ab in enumerate(ABS):
    y = Y[:, j]
    valid = ~np.isnan(y)
    clf = LogisticRegression(max_iter=2000, class_weight="balanced", C=1.0)
    clf.fit(X[valid], y[valid].astype(int))
    coef = clf.coef_[0]
    order = np.argsort(coef)[::-1]
    top50 = order[:50]
    top_amr = [int(n) for n in top50 if n in amr_nodes]
    expected = 50 * N_AMR / N_TOTAL

    detail = []
    for n in top50:
        if n in node_fam:
            detail.append({"node": int(n), "coef": float(coef[n]), "family": node_fam[n]})

    report[ab] = {
        "known_amr_in_top50": len(top_amr),
        "expected_random": round(expected, 2),
        "enrichment_x": round(len(top_amr) / expected, 1) if expected > 0 else None,
        "amr_coef_detail": detail,
        "top5_unlabeled_nodes": [int(n) for n in order[:5] if n not in amr_nodes],
    }

    print(f"=== {ab} ===")
    print(f"  known AMR nodes in top-50: {len(top_amr)} (random expectation {expected:.1f}x, "
          f"enrichment {len(top_amr)/expected:.1f}x)")
    if detail:
        for dd in detail:
            print(f"    node {dd['node']:5d} coef={dd['coef']:+.2f}  {dd['family']}")
    else:
        print("    (no CARD-labeled node in top 50)")
    print()

with open(OUT / "ast_interpretation.json", "w") as fh:
    json.dump(report, fh, indent=2)
print("saved ast_interpretation.json")
