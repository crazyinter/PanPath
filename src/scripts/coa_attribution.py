#!/usr/bin/env python3
"""约束优化归属 COA：共享节点 reads 在目标与背景间做带全局丰度约束的最优分配。
带边界的资源分配用拉格朗日乘子二分法精确求解，与 DLE 独立软归属对照。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import json
from pathlib import Path

import numpy as np

P = _ROOT
EV = P / "data/04_external/mock_evidence"
W6 = P / "data/05_results/wp6_mock"
W8 = P / "data/05_results/wp8_coa"
W8.mkdir(parents=True, exist_ok=True)
TRUTH = json.load(open(P / "data/04_external/mock_truth.json"))
bidx = np.load(W6 / "background_node_index.npz")
bg_species, bg_ident = bidx["bg_species"], bidx["bg_ident"]
specific = bg_species == 0
true_nodes = set(np.where(np.load(EV / "ecoli_1.npz")["g_reads"] > 0)[0])
order = sorted(TRUTH, key=lambda t: -TRUTH[t]["ecoli_fraction"])
TOTAL = 5_000_000
R_PURE = 0.3636
ALPHA = 60.0


def solve_allocation(c, s, lo, hi, target):
    """min sum (t-c)^2/s s.t. lo<=t<=hi, sum t=target；二分拉格朗日乘子。"""
    target = min(max(target, float(np.sum(lo))), float(np.sum(hi)))

    def t_of(lam):
        return np.clip(c - 0.5 * lam * s, lo, hi)

    lam_lo, lam_hi = -1e6, 1e6
    for _ in range(80):
        lam = 0.5 * (lam_lo + lam_hi)
        if np.sum(t_of(lam)) > target:
            lam_lo = lam
        else:
            lam_hi = lam
    return t_of(0.5 * (lam_lo + lam_hi))


rows = []
for tag in order:
    d = np.load(EV / f"{tag}.npz")
    g_reads, g_ident = d["g_reads"], d["g_ident"]
    hit = np.where(g_reads > 0)[0]
    sp_reads = float(np.sum(g_reads[specific]))
    f_est = min(sp_reads / TOTAL / R_PURE, 1.0)

    sh = hit[~specific[hit]]
    r = g_reads[sh].astype(float)
    e = g_ident[sh]
    b = bg_ident[sh]
    de, db = ALPHA * e, ALPHA * b
    mx = np.maximum(de, db)
    p_local = np.exp(de-mx) / (np.exp(de-mx) + np.exp(db-mx))

    c = r * p_local
    s = np.maximum(r, 1.0)
    target = max(f_est * TOTAL - sp_reads, 0.0)
    if len(sh):
        t = solve_allocation(c, s, np.zeros_like(r), r, target)
        q_sh = t / np.maximum(r, 1)
    else:
        q_sh = np.array([])

    q = np.zeros(22319)
    q[hit[specific[hit]]] = 0.97
    q[sh] = q_sh

    keep = set(np.where(q >= 0.5)[0])
    tp = len(keep & true_nodes)
    fp = len(keep - true_nodes)
    fn = len(true_nodes - keep)
    prec = tp / max(tp + fp, 1)
    rec = tp / max(len(true_nodes), 1)
    rows.append({"sample": tag, "f_true": TRUTH[tag]["ecoli_fraction"],
                 "f_est": round(f_est, 5), "TP": tp, "FP": fp, "FN": fn,
                 "precision": round(prec, 4), "recall": round(rec, 4),
                 "F1": round(2*prec*rec/max(prec+rec, 1e-9), 4)})

json.dump(rows, open(W8 / "coa_results.json", "w"), indent=2)
print(f"{'sample':>14}{'f_true':>8}{'TP':>5}{'FP':>5}{'FN':>5}{'prec':>7}{'rec':>7}{'F1':>7}")
for r in rows:
    print(f"{r['sample']:>14}{r['f_true']:>8.3f}{r['TP']:>5}{r['FP']:>5}{r['FN']:>5}"
          f"{r['precision']:>7.3f}{r['recall']:>7.3f}{r['F1']:>7.3f}")
