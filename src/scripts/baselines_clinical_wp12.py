"""WP12 临床推理链路基线：直接 ARG 命中规则（无训练）。

逻辑：节点级 AMR 注释来自 CARD 同源比对。对每个样本，若其 reads 证据命中了
带 AMR 注释的节点，即判耐药。这是 RGI/DeepARG 一类基于同源命中工具的核心机制，
不经过任何权重学习，作为 graph/linear LR 的对照基线。

分数 = 命中的 AMR 节点数（graph 与 linear 分别统计），用于计算 AUROC/AUPRC；
F1 以命中数 > 0 为判据。在全量样本、同一标签口径下评估。
用法（WSL panpath-ml）：
  python src/scripts/baselines_clinical_wp12.py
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
from sklearn.metrics import average_precision_score, f1_score, roc_auc_score

BASE = _ROOT
OUT = BASE / "data/05_results/wp12_baseline/clinical"
OUT.mkdir(parents=True, exist_ok=True)
N_NODES = 22319

# 节点级 AMR 标签（第 0 列）
node_labels = np.load(
    BASE / "data/03_processed/features_308/functional_labels.npy"
)
amr_nodes = np.where(node_labels[:, 0] == 1)[0]
print(f"AMR-annotated nodes: {len(amr_nodes)}")

# 队列
with open(BASE / "data/04_external/bvbrc/full_cohort.csv") as fh:
    gids = [r["genome_id"] for r in csv.DictReader(fh)]

# 表型
pheno = {}
with open(BASE / "data/04_external/bvbrc/phenotype_matrix.csv") as fh:
    reader = csv.DictReader(fh)
    antibiotics = [c for c in reader.fieldnames if c != "genome_id"]
    for r in reader:
        pheno[r["genome_id"]] = r

# 每样本命中 AMR 节点数
g_hit = np.zeros(len(gids), dtype=np.int32)
l_hit = np.zeros(len(gids), dtype=np.int32)
for i, gid in enumerate(gids):
    ef = BASE / f"data/04_external/full_evidence/{gid}.npz"
    e = np.load(ef)
    g_pres = e["g_reads"] > 0
    l_pres = e["l_reads"] > 0
    g_hit[i] = int(g_pres[amr_nodes].sum())
    l_hit[i] = int(l_pres[amr_nodes].sum())
print("evidence processed:", len(gids))

rows = []
for ab in antibiotics:
    y = np.array([pheno[g][ab].strip() for g in gids])
    valid = np.isin(y, ["0", "1"])
    yv = y[valid].astype(int)
    for vname, score in [("graph_arg_hit", g_hit[valid].astype(float)),
                        ("linear_arg_hit", l_hit[valid].astype(float))]:
        if np.unique(score).size < 2:
            auroc = np.nan
        else:
            auroc = roc_auc_score(yv, score)
        rows.append({
            "antibiotic": ab, "method": vname, "n": len(yv),
            "n_R": int(yv.sum()),
            "auroc": auroc,
            "auprc": average_precision_score(yv, score),
            "f1": f1_score(yv, (score > 0).astype(int)),
        })

with open(OUT / "arg_hit_rule.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

for m in ["graph_arg_hit", "linear_arg_hit"]:
    sub = [r for r in rows if r["method"] == m and not np.isnan(r["auroc"])]
    print(f"\n{m}: mean AUROC={np.mean([r['auroc'] for r in sub]):.3f} "
          f"AUPRC={np.mean([r['auprc'] for r in sub]):.3f} "
          f"F1={np.mean([r['f1'] for r in sub]):.3f}")
print("\nwrote", OUT / "arg_hit_rule.csv")
