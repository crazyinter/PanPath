#!/usr/bin/env python3
"""PanPath 双层证据框架 DLE（最终版）。
Step1 特异性节点驱动的物种检测与线性丰度估计；
Step2 节点分数归属：特异性节点硬归属，模糊节点以丰度后验主导、margin微调。"""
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
TRUTH = json.load(open(P / "data/04_external/mock_truth.json"))
bidx = np.load(W6 / "background_node_index.npz")
bg_species, bg_ident = bidx["bg_species"], bidx["bg_ident"]
specific = bg_species == 0
true_nodes = set(np.where(np.load(EV / "ecoli_1.npz")["g_reads"] > 0)[0])
order = sorted(TRUTH, key=lambda t: -TRUTH[t]["ecoli_fraction"])
TOTAL = 5_000_000
R_PURE = 0.3636  # 纯培养特异性reads比例，校准基准

rows, out_prob, summary = [], {}, {}
for tag in order:
    d = np.load(EV / f"{tag}.npz")
    hit = np.where(d["g_reads"] > 0)[0]
    # Step1：特异性节点丰度估计
    sp_reads = float(np.sum(d["g_reads"][specific]))
    f_est = min(sp_reads / TOTAL / R_PURE, 1.0)

    # Step2：分数归属
    q = np.zeros(22319)
    sp_hits = hit[specific[hit]]
    q[sp_hits] = 0.97
    sh_hits = hit[~specific[hit]]
    if len(sh_hits):
        margin = d["g_ident"][sh_hits] - bg_ident[sh_hits]
        q[sh_hits] = np.clip(f_est + 0.5 * margin, 0.0, 0.99)

    # 硬归属评估（阈值0.5）
    keep = set(np.where(q >= 0.5)[0])
    tp = len(keep & true_nodes); fp = len(keep - true_nodes)
    fn = len(true_nodes - keep)
    prec = tp / max(tp + fp, 1); rec = tp / max(len(true_nodes), 1)
    rows.append({"sample": tag, "f_true": TRUTH[tag]["ecoli_fraction"],
                 "f_est": round(f_est, 5), "TP": tp, "FP": fp, "FN": fn,
                 "precision": round(prec, 4), "recall": round(rec, 4),
                 "F1": round(2*prec*rec/max(prec+rec, 1e-9), 4)})
    out_prob[tag] = q
    summary[tag] = {"f_true": TRUTH[tag]["ecoli_fraction"], "f_est": f_est}

np.savez(W6 / "basm_probabilities.npz", **out_prob)
print(f"{'sample':>14} {'f_true':>7} {'f_est':>8} {'TP':>5} {'FP':>5} "
      f"{'FN':>5} {'prec':>6} {'rec':>6} {'F1':>6}")
for r in rows:
    print(f"{r['sample']:>14} {r['f_true']:>7} {r['f_est']:>8} {r['TP']:>5} "
          f"{r['FP']:>5} {r['FN']:>5} {r['precision']:>6} {r['recall']:>6} {r['F1']:>6}")
json.dump(rows, open(W6 / "basm_results.json", "w"), indent=2)
json.dump(summary, open(W6 / "fractional_attribution.json", "w"), indent=2)
