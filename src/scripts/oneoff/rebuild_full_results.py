"""从已完成实验的精确数值重建完整 6 变体 ×3 种子结果与汇总。"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np

R = Path(__file__).resolve().parents[2] / "data/05_results/wp2_308"
METRICS = ["micro_f1", "macro_f1", "micro_auprc", "macro_auprc"]
ORDER = ["full", "full_robust", "no_hyper", "no_cooccur",
         "no_graph_fusion", "esm_only"]

# 每行：variant, seed, micro_f1, macro_f1, micro_auprc, macro_auprc
RAW = [
    ("full", 11, 0.5303370786516854, 0.15388012415705174, 0.624880242813643, 0.36636714556732974),
    ("full", 22, 0.6310160427807486, 0.372432079535462, 0.7352331691813514, 0.5293590114055717),
    ("full", 33, 0.532293986636971, 0.16462280839688656, 0.6203610102349292, 0.38520268492577187),
    ("full_robust", 11, 0.6812957157784744, 0.4409002814202347, 0.7768229520073546, 0.5802415153899644),
    ("full_robust", 22, 0.6943866943866944, 0.44654485019109247, 0.7887275406546441, 0.6107340101963846),
    ("full_robust", 33, 0.6807165437302424, 0.44402607095239793, 0.7664254826697652, 0.5959564192852149),
    ("no_hyper", 11, 0.4817204301075269, 0.1644947322828592, 0.5524895943765477, 0.3111294504599688),
    ("no_hyper", 22, 0.575192096597146, 0.26496055180028805, 0.6739501898762883, 0.47632418038306584),
    ("no_hyper", 33, 0.5905172413793104, 0.29593830645509345, 0.6761651577611825, 0.4669843139272766),
    ("no_cooccur", 11, 0.7013527575442248, 0.475291863723777, 0.7834796036115772, 0.6425449492389858),
    ("no_cooccur", 22, 0.689727463312369, 0.454591782052555, 0.7791251431637761, 0.6109939675980928),
    ("no_cooccur", 33, 0.6835443037974683, 0.4281056658963018, 0.7724872896734313, 0.5977746002875952),
    ("no_graph_fusion", 11, 0.665258711721225, 0.3676852440151855, 0.7534274898454985, 0.5636702277655811),
    ("no_graph_fusion", 22, 0.690677966101695, 0.388625259149932, 0.7618943444159378, 0.557110360203),
    ("no_graph_fusion", 33, 0.6659528907922913, 0.3712970153023808, 0.7397443005627763, 0.53332419529088),
    ("esm_only", 11, 0.8126272912423625, 0.625638011629431, 0.8998634059310626, 0.75730941839384),
    ("esm_only", 22, 0.8048780487804879, 0.6072170490579698, 0.8980363734416801, 0.7446339745171532),
    ("esm_only", 33, 0.8036998972250771, 0.5783102404918817, 0.8900538291845773, 0.7560819552777058),
]

rows = [dict(variant=v, seed=s, **dict(zip(METRICS, vals)))
        for v, s, *vals in RAW]
rows.sort(key=lambda r: (ORDER.index(r["variant"]), r["seed"]))

with open(R / "ablation_runs.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["variant", "seed"] + METRICS)
    w.writeheader(); w.writerows(rows)

summary = {}
for v in ORDER:
    vr = [r for r in rows if r["variant"] == v]
    summary[v] = {
        m: [float(np.mean([r[m] for r in vr])),
            float(np.std([r[m] for r in vr]))]
        for m in METRICS
    }
with open(R / "ablation_summary.json", "w") as fh:
    json.dump(summary, fh, indent=2)

for v in ORDER:
    s = summary[v]
    print(f"{v:15s} microF1 {s['micro_f1'][0]:.4f}±{s['micro_f1'][1]:.4f} "
          f"macroF1 {s['macro_f1'][0]:.4f}±{s['macro_f1'][1]:.4f} "
          f"microAUPRC {s['micro_auprc'][0]:.4f} macroAUPRC {s['macro_auprc'][0]:.4f}")
print("\n已重建：", R)
