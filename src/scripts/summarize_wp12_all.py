"""WP12 三链路统一实测总汇总：整合建图、注释、临床的本地可比数值。

输出 wp12_unified_summary.json，作为论文正文/附件三链路对比表的数据源。
所有数值来自本地统一数据/划分/指标下的实测，文献数值不在此文件（单独标注）。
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
WP = BASE / "data/05_results/wp12_baseline"
out = WP / "wp12_unified_summary.json"

summary = {}

# ---- 链路 1：建图（50 株统一子集）----
summary["link1_graph_building"] = json.loads(
    (WP / "graph_baseline_summary.json").read_text()
)

# ---- 链路 2：注释（统一节点/标签/划分，多种子）----
ann = json.loads((WP / "annotation/baseline_summary.json").read_text())
# 纳入 WP2 完整 R-PGAT 与内部消融（同一评估口径）
wp2_abl = json.loads(
    (BASE / "data/05_results/wp2_308/ablation_summary.json").read_text()
)
link2 = {}
for name, m in ann.items():
    link2[name] = {
        "micro_f1": m["micro_f1"][0], "micro_f1_std": m["micro_f1"][1],
        "macro_f1": m["macro_f1"][0],
        "micro_auprc": m["micro_auprc"][0], "micro_auprc_std": m["micro_auprc"][1],
        "macro_auprc": m["macro_auprc"][0],
    }
# full R-PGAT 与消融（ablation_summary 字段为 [mean,std]）
for name in ["full", "full_robust", "no_cooccur", "no_hyper", "no_graph_fusion"]:
    if name in wp2_abl:
        m = wp2_abl[name]
        link2[f"rpgat_{name}"] = {
            "micro_f1": m["micro_f1"][0], "micro_f1_std": m["micro_f1"][1],
            "macro_f1": m["macro_f1"][0],
            "micro_auprc": m["micro_auprc"][0], "micro_auprc_std": m["micro_auprc"][1],
            "macro_auprc": m["macro_auprc"][0],
        }
summary["link2_annotation"] = link2

# ---- 链路 3：临床推理（全量 9412 株，33 抗生素）----
# graph/linear LR 均值
rows = list(csv.DictReader(
    open(BASE / "data/05_results/wp4_full/full_grouped_cv.csv")))
link3 = {}
for view in ["graph", "linear"]:
    sub = [r for r in rows if r["view"] == view]
    link3[f"{view}_lr"] = {
        "mean_auroc": round(float(np.mean([float(r["auroc"]) for r in sub])), 4),
        "mean_auprc": round(float(np.mean([float(r["auprc"]) for r in sub])), 4),
        "mean_f1": round(float(np.mean([float(r["f1"]) for r in sub])), 4),
        "n_antibiotics": len(sub),
    }
# 直接 ARG 命中规则
hit_rows = list(csv.DictReader(open(WP / "clinical/arg_hit_rule.csv")))
for method in ["graph_arg_hit", "linear_arg_hit"]:
    sub = [r for r in hit_rows if r["method"] == method]
    vals = [r for r in sub if r["auroc"] not in ("nan", "")]
    link3[method] = {
        "mean_auroc": round(float(np.mean([float(r["auroc"]) for r in vals])), 4),
        "mean_auprc": round(float(np.mean([float(r["auprc"]) for r in sub])), 4),
        "mean_f1": round(float(np.mean([float(r["f1"]) for r in sub])), 4),
        "n_antibiotics": len(sub),
    }
summary["link3_clinical"] = link3

out.write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
print("\nwrote", out)
