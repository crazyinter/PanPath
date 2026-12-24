#!/usr/bin/env python3
"""评估mock各丰度下图/线性锚定的真节点召回与假阳性（无过滤基线）。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import json
from pathlib import Path

import numpy as np

EV = (_ROOT / "data/04_external/mock_evidence")
TRUTH = json.load(open(str(_ROOT / "data/04_external/mock_truth.json")))
OUT = (_ROOT / "data/05_results/wp6_mock")
OUT.mkdir(parents=True, exist_ok=True)
order = sorted(TRUTH, key=lambda t: -TRUTH[t]["ecoli_fraction"])

pure = np.load(EV / "ecoli_1.npz")
true_sets = {"graph": set(np.where(pure["g_reads"] > 0)[0]),
             "linear": set(np.where(pure["l_reads"] > 0)[0])}

rows = []
profile = {"graph": {"TP": [], "FP": []}, "linear": {"TP": [], "FP": []}}
for tag in order:
    d = np.load(EV / f"{tag}.npz")
    frac = TRUTH[tag]["ecoli_fraction"]
    for view, rkey, idkey in [("graph", "g_reads", "g_ident"),
                              ("linear", "l_reads", "l_ident")]:
        hit = set(np.where(d[rkey] > 0)[0])
        truth = true_sets[view]
        tp = hit & truth
        fp = hit - truth
        fn = truth - hit
        prec = len(tp) / max(len(hit), 1)
        rec = len(tp) / max(len(truth), 1)
        rows.append({"sample": tag, "ecoli_fraction": frac, "view": view,
                     "hit_nodes": len(hit), "TP": len(tp), "FP": len(fp),
                     "FN": len(fn), "precision": round(prec, 4),
                     "recall": round(rec, 4),
                     "F1": round(2 * prec * rec / max(prec + rec, 1e-9), 4)})
        if tag not in ("ecoli_1",):
            for n in tp:
                profile[view]["TP"].append((int(d[rkey][n]), float(d[idkey][n])))
            for n in fp:
                profile[view]["FP"].append((int(d[rkey][n]), float(d[idkey][n])))

import csv
with open(OUT / "mock_baseline.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)

for r in rows:
    print(f"{r['sample']:>14} {r['view']:>6} f={r['ecoli_fraction']:<6} "
          f"TP={r['TP']:>4} FP={r['FP']:>4} recall={r['recall']:.3f} "
          f"precision={r['precision']:.3f} F1={r['F1']:.3f}")

print("\n=== reads/identity 分布（除纯培养外，指导阈值）===")
for view in ("graph", "linear"):
    for kind in ("TP", "FP"):
        arr = np.array(profile[view][kind])
        if len(arr):
            print(f"{view} {kind}: n={len(arr)} reads中位={np.median(arr[:,0]):.0f} "
                  f"ident中位={np.median(arr[:,1]):.4f} ident 5%={np.percentile(arr[:,1],5):.4f}")
