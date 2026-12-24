#!/usr/bin/env python3
"""WP5.2: 机制优先的低维/门控融合，避免高维 presence 淹没突变信号。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable project root ---

import csv
from pathlib import Path
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score, average_precision_score

G = _ROOT
PILOT = (_WORK / "panpath_anchor/pilot")
RES = G / "data/05_results/wp5_mutation"

mf = np.load(str(_WORK / "panpath_anchor/mutation/pilot_mut_features.npz"),
             allow_pickle=True)
gids = list(mf["gids"]); Xmut = mf["X"]; y = mf["y"]
n, nnodes = len(gids), 22319
Gpres = np.zeros((n, nnodes))
for i, g in enumerate(gids):
    Gpres[i] = (np.load(PILOT / g / "node_evidence_minimap.npz")["node_reads"] > 0)

st = {}
for r in csv.DictReader(open(G / "data/04_external/bvbrc/pilot_mlst.csv")):
    st[r["genome_id"]] = r["st"]
groups = np.array([st.get(g, "NA") for g in gids])
group_split = list(GroupKFold(5).split(np.zeros(n), y, groups))


def score(split, builder):
    aucs, aps = [], []
    for tr, te in split:
        Xtr, Xte = builder(tr, te)
        clf = LogisticRegression(max_iter=2000).fit(Xtr, y[tr])
        p = clf.predict_proba(Xte)[:, 1]
        aucs.append(roc_auc_score(y[te], p)); aps.append(average_precision_score(y[te], p))
    return np.mean(aucs), np.mean(aps)


def topk_builder(K):
    def b(tr, te):
        # 折内用点二列相关选 top-K 图节点，避免泄漏
        mu = y[tr].mean()
        corr = np.abs(np.array([np.corrcoef(Gpres[tr, j], y[tr])[0, 1]
                                if Gpres[tr, j].std() > 0 else 0
                                for j in range(nnodes)]))
        sel = np.argsort(corr)[-K:]
        Xtr = np.hstack([Xmut[tr], Gpres[np.ix_(tr, sel)]]).astype(float)
        Xte = np.hstack([Xmut[te], Gpres[np.ix_(te, sel)]]).astype(float)
        return Xtr, Xte
    return b


def gated_builder(tr, te):
    # 门控：突变计数 + 突变×图证据覆盖交互；低维、机制可解释
    nmut = Xmut.sum(1, keepdims=True)
    amr_cov = Gpres[tr].mean(1, keepdims=True) if False else None
    def feat(idx):
        nm = Xmut[idx].sum(1, keepdims=True)
        # 图中可移动 AMR 元件覆盖：用全队列 presence 行和（折内不依赖标签，安全）
        mobile = Gpres[idx].sum(1, keepdims=True)
        interact = nm * mobile
        return np.hstack([Xmut[idx], nm, mobile, interact]).astype(float)
    return feat(tr), feat(te)


for K in [20, 50, 100]:
    a, p = score(group_split, topk_builder(K))
    print(f"mutation+graph top{K:<3d} grouped: AUROC={a:.3f} AUPRC={p:.3f}")
a, p = score(group_split, gated_builder)
print(f"gated/mechanism-first grouped: AUROC={a:.3f} AUPRC={p:.3f}")
