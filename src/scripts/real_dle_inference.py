#!/usr/bin/env python3
"""真实宏基因组 ERR10298189 的 DLE 归属 + 深度归一化表型推理。
真实样本无 AST 金标准，只输出物种检测、丰度、节点归属与各抗生素概率。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
import json
from pathlib import Path

import numpy as np
from sklearn.linear_model import LogisticRegression

P = _ROOT
W6R = P / "data/05_results/wp6_real"
W6R.mkdir(parents=True, exist_ok=True)
W6 = P / "data/05_results/wp6_mock"
ABS = ["ciprofloxacin", "ceftazidime", "gentamicin", "ampicillin",
       "trimethoprim/sulfamethoxazole", "meropenem"]
TRAIN_DEPTH = 300_000
TOTAL_READS = 1_012_566
R_PURE = 0.3636
DET_LIMIT = 0.003
rng = np.random.default_rng(20261218)

# 背景索引与特异性划分
bidx = np.load(W6 / "background_node_index.npz")
bg_species, bg_ident = bidx["bg_species"], bidx["bg_ident"]
specific = bg_species == 0

# 真实证据
d = np.load(P / "data/04_external/real_evidence/ERR10298189.npz")
g_reads, g_ident = d["g_reads"], d["g_ident"]
hit = np.where(g_reads > 0)[0]

# ---- Step1 特异性节点驱动的检测与丰度 ----
sp_hits = hit[specific[hit]]
sh_hits = hit[~specific[hit]]
sp_reads = float(np.sum(g_reads[specific]))
sh_reads = float(np.sum(g_reads[~specific]))
f_est = min(sp_reads / TOTAL_READS / R_PURE, 1.0)
detected = f_est > DET_LIMIT

# ---- Step2 节点归属 ----
q = np.zeros(22319)
q[sp_hits] = 0.97
if len(sh_hits):
    margin = g_ident[sh_hits] - bg_ident[sh_hits]
    q[sh_hits] = np.clip(f_est + 0.5 * margin, 0.0, 0.99)
hard_keep = set(np.where(q >= 0.5)[0])

# ---- 训练标准 WP4 模型 ----
with open(P / "data/04_external/bvbrc/full_cohort.csv") as fh:
    gids = [r["genome_id"] for r in csv.DictReader(fh)]
pheno = {}
with open(P / "data/04_external/bvbrc/phenotype_matrix.csv") as fh:
    for r in csv.DictReader(fh):
        pheno[r["genome_id"]] = r
Xg = np.zeros((len(gids), 22319), dtype=np.uint8)
for i, g in enumerate(gids):
    Xg[i] = (np.load(P / f"data/04_external/full_evidence/{g}.npz")["g_reads"] > 0)
models = {}
for ab in ABS:
    y = np.array([pheno[g][ab] for g in gids])
    valid = np.isin(y, ["0", "1"])
    models[ab] = LogisticRegression(max_iter=2000, class_weight="balanced").fit(
        Xg[valid], y[valid].astype(int))
print("standard models trained", flush=True)

# ---- 深度归一化表型推理 ----
n_eco = max(f_est * TOTAL_READS, 1)
factor = min(TRAIN_DEPTH / n_eco, 1.0)
norm = rng.binomial(g_reads, factor) if factor < 1 else g_reads
x = (norm > 0).astype(np.uint8).reshape(1, -1)
probs = {}
for ab in ABS:
    probs[ab] = round(float(models[ab].predict_proba(x)[0, 1]), 3) if detected else None

result = {
    "run": "ERR10298189",
    "total_reads": TOTAL_READS,
    "graph_aligned_reads": int(g_reads.sum()),
    "graph_hit_nodes": int(len(hit)),
    "specific_hits": int(len(sp_hits)),
    "shared_hits": int(len(sh_hits)),
    "specific_reads": int(sp_reads),
    "shared_reads": int(sh_reads),
    "f_est": round(f_est, 5),
    "detected": bool(detected),
    "hard_attributed_nodes": int(len(hard_keep)),
    "depth_factor": round(float(factor), 4),
    "estimated_ecoli_reads": int(round(n_eco)),
    "amr_probabilities": probs,
}
json.dump(result, open(W6R / "real_dle_inference.json", "w"), indent=2)

print("\n=== 真实宏基因组 DLE 分析 ===")
print(f"总 reads: {TOTAL_READS}")
print(f"图锚定 reads: {int(g_reads.sum())} ({g_reads.sum()/TOTAL_READS*100:.2f}%)")
print(f"命中节点: {len(hit)} = 特异性 {len(sp_hits)} + 共享 {len(sh_hits)}")
print(f"特异性 reads: {int(sp_reads)}, 共享 reads: {int(sh_reads)}")
print(f"大肠杆菌丰度估计 f_est = {f_est:.5f}  检测限 {DET_LIMIT}")
print(f"物种检测: {'检出' if detected else '未检出'}")
print(f"硬归属节点数: {len(hard_keep)}; 深度归一化因子: {factor:.4f}; "
      f"等效大肠杆菌 reads ≈ {n_eco:.0f}")
if detected:
    print("\n抗生素耐药概率（深度归一化后）:")
    for ab in ABS:
        print(f"  {ab:<32} p={probs[ab]:.3f}")
else:
    print("\n大肠杆菌未达检测限，不做物种级表型归因；群落层耐药基因见第一层 presence。")
