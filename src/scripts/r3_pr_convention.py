import glob
import json
import os
import numpy as np
from sklearn.metrics import average_precision_score, precision_recall_curve, auc

base = r"G:\DoubaoData\chats\2026-12-17\PanPath"
files = sorted(glob.glob(os.path.join(base, "data", "05_results", "wp16_stats",
                                      "frozen_oof", "*.npz")))

def trap_ap(y, score):
    prec, rec, _ = precision_recall_curve(y, score)
    # recall is descending; reverse for ascending integration
    return auc(rec[::-1], prec[::-1])

out = {}
g_diffs, l_diffs = [], []
for fp in files:
    d = np.load(fp, allow_pickle=True)
    name = str(d["antibiotic"])
    y = d["y"].astype(int)
    g_ap = average_precision_score(y, d["graph"])
    l_ap = average_precision_score(y, d["linear"])
    g_tr = trap_ap(y, d["graph"])
    l_tr = trap_ap(y, d["linear"])
    gd = abs(g_tr - g_ap)
    ld = abs(l_tr - l_ap)
    g_diffs.append(gd)
    l_diffs.append(ld)
    out[name] = {"graph_step": round(g_ap, 6), "graph_trap": round(g_tr, 6),
                 "graph_absdiff": round(gd, 6),
                 "linear_step": round(l_ap, 6), "linear_trap": round(l_tr, 6),
                 "linear_absdiff": round(ld, 6)}

res = {"per_task": out,
       "graph_max_absdiff": round(float(max(g_diffs)), 6),
       "graph_argmax": [k for k, v in out.items()
                        if abs(v["graph_absdiff"] - max(g_diffs)) < 1e-9],
       "linear_max_absdiff": round(float(max(l_diffs)), 6),
       "linear_argmax": [k for k, v in out.items()
                         if abs(v["linear_absdiff"] - max(l_diffs)) < 1e-9]}
outp = os.path.join(base, "data", "05_results", "wp16_stats",
                    "r3_pr_convention.json")
with open(outp, "w") as f:
    json.dump(res, f, indent=2)
print("graph max", res["graph_max_absdiff"], res["graph_argmax"])
print("linear max", res["linear_max_absdiff"], res["linear_argmax"])
print("saved", outp)
