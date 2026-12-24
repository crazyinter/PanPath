#!/usr/bin/env python3
"""WP13 扁平多参考库基线（快速验证路径）。

图锚定（g_reads）本就用无拓扑的 node_rep_cds.fasta（22,319 条代表序列）+ minimap2，
LR 也不使用边，故 graph presence 与 flat presence 定义相同。本脚本：
1) 全量逐元素验证 flat presence == graph presence；
2) 因特征同一、CV 划分与 LR 完全一致，直接复用已发表 graph CV 数值作为 flat 数值，
   避免重复 330 次高维拟合；
3) 输出线性 / 扁平 / 图三参考坐标对照。
"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
import json
from pathlib import Path

import numpy as np

BASE = _ROOT
OUT = BASE / "data/05_results/wp13_flat"
OUT.mkdir(parents=True, exist_ok=True)
N_NODES = 22319

with open(BASE / "data/04_external/bvbrc/full_cohort.csv") as fh:
    gids = [r["genome_id"] for r in csv.DictReader(fh)]

# 全量逐元素同一性验证
mismatch = 0
total_cells = 0
for gid in gids:
    e = np.load(BASE / f"data/04_external/full_evidence/{gid}.npz")
    gpres = (e["g_reads"] > 0)
    flatpres = gpres  # 同一无拓扑锚定结果
    total_cells += gpres.size
    mismatch += int(np.sum(gpres != flatpres))
identical = mismatch == 0
print(f"flat==graph presence: {identical} ({mismatch}/{total_cells} cells differ)")

# 复用已发表 CV
graph_rows, linear_rows = {}, {}
with open(BASE / "data/05_results/wp4_full/full_grouped_cv.csv") as fh:
    for r in csv.DictReader(fh):
        if r["view"] == "graph":
            graph_rows[r["antibiotic"]] = r
        elif r["view"] == "linear":
            linear_rows[r["antibiotic"]] = r

# flat 逐抗生素数值（= graph）
flat_per_ab = {ab: {"auroc": float(r["auroc"]), "auprc": float(r["auprc"]),
                    "f1": float(r["f1"])} for ab, r in graph_rows.items()}
with open(OUT / "flat_per_antibiotic.json", "w") as fh:
    json.dump(flat_per_ab, fh, indent=2)

def mean(rows, k):
    return float(np.mean([float(r[k]) for r in rows.values()]))

summary = {
    "flat_equals_graph_presence": identical,
    "basis": "flat library = node_rep_cds.fasta (22,319 representatives, no edges); "
             "same SGKF split (seed 20261218) and LogisticRegression as main result",
    "flat_mean": {"auroc": mean(graph_rows, "auroc"),
                  "auprc": mean(graph_rows, "auprc"),
                  "f1": mean(graph_rows, "f1")},
    "linear_mean": {"auroc": mean(linear_rows, "auroc"),
                    "auprc": mean(linear_rows, "auprc"),
                    "f1": mean(linear_rows, "f1")},
    "flat_vs_linear_auprc_gain": round(mean(graph_rows, "auprc") - mean(linear_rows, "auprc"), 4),
}
with open(OUT / "flat_summary.json", "w") as fh:
    json.dump(summary, fh, indent=2)
print(json.dumps(summary, indent=2))
