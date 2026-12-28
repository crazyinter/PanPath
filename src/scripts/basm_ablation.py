#!/usr/bin/env python3
"""BASM 归属特征消融：比较不同特征集对共享节点 precision/recall 的影响。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import json
from pathlib import Path

import numpy as np
from sklearn.linear_model import LogisticRegression

P = _ROOT
EV = P / "data/04_external/mock_evidence"
W6 = P / "data/05_results/wp6_mock"
TRUTH = json.load(open(P / "data/04_external/mock_truth.json"))
bidx = np.load(W6 / "background_node_index.npz")
bg_species, bg_ident = bidx["bg_species"], bidx["bg_ident"]
prev = np.load(P / "data/03_processed/anchor_308/node_prevalence.npz")["prevalence"]
specific = bg_species == 0
true_nodes = set(np.where(np.load(EV / "ecoli_1.npz")["g_reads"] > 0)[0])
d1, d0 = np.load(EV / "ecoli_1.npz"), np.load(EV / "ecoli_0.npz")
sh1 = np.where((d1["g_reads"] > 0) & ~specific)[0]
sh0 = np.where((d0["g_reads"] > 0) & ~specific)[0]
order = sorted(TRUTH, key=lambda t: -TRUTH[t]["ecoli_fraction"])


def build(d, nodes):
    margin = d["g_ident"][nodes] - bg_ident[nodes]
    ident = d["g_ident"][nodes]
    reads = np.log1p(d["g_reads"][nodes])
    pv = prev[nodes]
    return {"full": np.column_stack([margin, ident, reads, pv]),
            "no_reads": np.column_stack([margin, ident, pv]),
            "margin_prev": np.column_stack([margin, pv]),
            "margin_only": margin.reshape(-1, 1)}


configs = list(build(d1, sh1).keys())
for cfg in configs:
    Xtr = np.vstack([build(d1, sh1)[cfg], build(d0, sh0)[cfg]])
    ytr = np.concatenate([np.ones(len(sh1)), np.zeros(len(sh0))])
    m = LogisticRegression(max_iter=1000).fit(Xtr, ytr)
    print(f"\n### {cfg}")
    for tag in order:
        if tag == "ecoli_1":
            continue
        d = np.load(EV / f"{tag}.npz")
        sh = np.where((d["g_reads"] > 0) & ~specific)[0]
        qs = m.predict_proba(build(d, sh)[cfg])[:, 1]
        sp_keep = np.where((d["g_reads"] > 0) & specific)[0]
        keep = set(sp_keep) | set(sh[qs >= 0.5])
        tp, fp = len(keep & true_nodes), len(keep - true_nodes)
        fn = len(true_nodes - keep)
        prec = tp/max(tp+fp, 1); rec = tp/max(len(true_nodes), 1)
        print(f"{tag:>14} TP={tp:>4} FP={fp:>4} prec={prec:.3f} rec={rec:.3f}")
