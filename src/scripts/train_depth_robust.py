#!/usr/bin/env python3
"""深度稳健表型模型：对全量reads计数做二项式多深度降采样增强，
训练稀疏logreg，使表型预测对测序深度/物种丰度稳健。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix, vstack
from sklearn.linear_model import LogisticRegression

P = _ROOT
W6 = P / "data/05_results/wp6_mock"
ABS = ["ciprofloxacin", "ceftazidime", "gentamicin", "ampicillin",
       "trimethoprim/sulfamethoxazole", "meropenem"]
DEPTHS = [1.0, 0.5, 0.2, 0.1, 0.05, 0.02]
rng = np.random.default_rng(20261218)

with open(P / "data/04_external/bvbrc/full_cohort.csv") as fh:
    gids = [r["genome_id"] for r in csv.DictReader(fh)]
pheno = {}
with open(P / "data/04_external/bvbrc/phenotype_matrix.csv") as fh:
    for r in csv.DictReader(fh):
        pheno[r["genome_id"]] = r

# 加载全量计数
C = np.zeros((len(gids), 22319), dtype=np.int32)
for i, g in enumerate(gids):
    C[i] = np.load(P / f"data/04_external/full_evidence/{g}.npz")["g_reads"]
print("loaded counts", C.shape, flush=True)

# 多深度增强（稀疏）
blocks, labels_per_ab = [], {ab: [] for ab in ABS}
keep_gids = []
for d in DEPTHS:
    sub = rng.binomial(C, d) if d < 1 else C
    blocks.append(csr_matrix((sub > 0).astype(np.uint8)))
    for ab in ABS:
        labels_per_ab[ab].extend([pheno[g][ab] for g in gids])
    keep_gids.extend(gids)
Xa = vstack(blocks).tocsr()
print("augmented matrix:", Xa.shape, flush=True)

frac = json.load(open(W6 / "fractional_attribution.json"))
models, report = {}, []
for ab in ABS:
    yall = np.array(labels_per_ab[ab])
    valid = np.isin(yall, ["0", "1"]); yv = yall[valid].astype(int)
    clf = LogisticRegression(max_iter=2000, class_weight="balanced",
                             solver="liblinear")
    clf.fit(Xa[valid], yv)
    models[ab] = clf
    print(f"trained {ab}", flush=True)

# 对 mock 各样本预测（任意深度）
DET_LIMIT = 0.003
rows = []
for tag in sorted(frac):
    f_est = frac[tag]["f_est"]; detected = f_est > DET_LIMIT
    x = csr_matrix((np.load(P / f"data/04_external/mock_evidence/{tag}.npz")["g_reads"] > 0)
                   .astype(np.uint8).reshape(1, -1))
    for ab in ABS:
        p = float(models[ab].predict_proba(x)[0, 1])
        tl = pheno["562.100023"][ab]
        if detected:
            correct = int((p >= 0.5) == (tl == "1"))
        else:
            correct = None
        rows.append({"sample": tag, "antibiotic": ab, "true": tl,
                     "p": round(p, 3), "correct": correct})
json.dump(rows, open(W6 / "depth_robust_inference.json", "w"), indent=2)
for tag in sorted(frac):
    line = f"{tag:>14} "
    for ab in ABS:
        r = next(x for x in rows if x["sample"] == tag and x["antibiotic"] == ab)
        mark = ("✓" if r["correct"] else "✗") if r["correct"] is not None else "–"
        line += f"{ab[:6]}={r['p']:>5}{mark} "
    print(line)
judged = [r for r in rows if r["correct"] is not None]
print(f"\n可归因样本正确率: {sum(r['correct'] for r in judged)}/{len(judged)}")
