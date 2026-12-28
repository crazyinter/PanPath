"""从已完成实验的精确数值重建集合级 6 配置 ×3 种子最终结果。"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np

R = Path(__file__).resolve().parents[2] / "data/05_results/wp2_308_set"
METRICS = ["micro_f1", "macro_f1", "mAP"]
ORDER = ["full_pma", "full_mean", "no_hyper_pma", "no_cooccur_pma",
         "no_graph_pma", "esm_mean"]

# (config, seed, micro_f1, macro_f1, mAP)
RAW = [
    ("full_pma", 11, 0.8987, 0.8595, 0.9511),
    ("full_pma", 22, 0.9122, 0.8799, 0.9394),
    ("full_pma", 33, 0.9144, 0.8708, 0.9310),
    ("full_mean", 11, 0.7457, 0.7088, 0.8309),
    ("full_mean", 22, 0.8532, 0.7847, 0.8460),
    ("full_mean", 33, 0.8462, 0.7802, 0.8143),
    ("no_hyper_pma", 11, 0.8731, 0.8209, 0.8930),
    ("no_hyper_pma", 22, 0.9301, 0.9013, 0.9590),
    ("no_hyper_pma", 33, 0.9045, 0.8695, 0.8829),
    ("no_cooccur_pma", 11, 0.9020, 0.8923, 0.9334),
    ("no_cooccur_pma", 22, 0.9014, 0.8911, 0.9325),
    ("no_cooccur_pma", 33, 0.8902, 0.8640, 0.9115),
    ("no_graph_pma", 11, 0.9045, 0.8498, 0.9128),
    ("no_graph_pma", 22, 0.9111, 0.8930, 0.9521),
    ("no_graph_pma", 33, 0.9032, 0.8776, 0.9219),
    ("esm_mean", 11, 0.7937, 0.7731, 0.8331),
    ("esm_mean", 22, 0.7937, 0.7731, 0.8331),
    ("esm_mean", 33, 0.7937, 0.7731, 0.8331),
]

rows = [dict(config=c, seed=s, **dict(zip(METRICS, vals)))
        for c, s, *vals in RAW]
rows.sort(key=lambda r: (ORDER.index(r["config"]), r["seed"]))

with open(R / "set_ablation_runs.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["config", "seed"] + METRICS)
    w.writeheader(); w.writerows(rows)

summary = {}
for c in ORDER:
    vr = [r for r in rows if r["config"] == c]
    summary[c] = {
        m: [float(np.mean([r[m] for r in vr])),
            float(np.std([r[m] for r in vr]))]
        for m in METRICS
    }
with open(R / "set_ablation_summary.json", "w") as fh:
    json.dump(summary, fh, indent=2)

for c in ORDER:
    s = summary[c]
    print(f"{c:15s} microF1 {s['micro_f1'][0]:.4f}±{s['micro_f1'][1]:.4f} "
          f"macroF1 {s['macro_f1'][0]:.4f}±{s['macro_f1'][1]:.4f} "
          f"mAP {s['mAP'][0]:.4f}±{s['mAP'][1]:.4f}")
print("\n已重建：", R)
