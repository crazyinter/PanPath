#!/usr/bin/env python3
"""深度归一化表型推理：标准WP4模型(30万reads训练)，
对mock样本按目标物种等效reads二项式降采样到训练深度后再预测。"""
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
W6 = P / "data/05_results/wp6_mock"
ABS = ["ciprofloxacin", "ceftazidime", "gentamicin", "ampicillin",
       "trimethoprim/sulfamethoxazole", "meropenem"]
TRAIN_DEPTH = 300_000; TOTAL = 5_000_000; DET_LIMIT = 0.003
rng = np.random.default_rng(20261218)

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
print("trained standard models", flush=True)

frac = json.load(open(W6 / "fractional_attribution.json"))
rows = []
for tag in sorted(frac):
    f_est = frac[tag]["f_est"]; detected = f_est > DET_LIMIT
    g_reads = np.load(P / f"data/04_external/mock_evidence/{tag}.npz")["g_reads"]
    n_eco = max(f_est * TOTAL, 1)
    factor = min(TRAIN_DEPTH / n_eco, 1.0)
    norm = rng.binomial(g_reads, factor) if factor < 1 else g_reads
    x = (norm > 0).astype(np.uint8).reshape(1, -1)
    for ab in ABS:
        p = float(models[ab].predict_proba(x)[0, 1])
        tl = pheno["562.100023"][ab]
        correct = int((p >= 0.5) == (tl == "1")) if detected else None
        rows.append({"sample": tag, "antibiotic": ab, "true": tl,
                     "p": round(p, 3), "correct": correct})
json.dump(rows, open(W6 / "depth_normalized_inference.json", "w"), indent=2)

for tag in sorted(frac):
    line = f"{tag:>14} f={frac[tag]['f_est']:.4f} "
    for ab in ABS:
        r = next(x for x in rows if x["sample"] == tag and x["antibiotic"] == ab)
        mark = ("✓" if r["correct"] else "✗") if r["correct"] is not None else "–"
        line += f"{ab[:6]}={r['p']:>5}{mark} "
    print(line)
judged = [r for r in rows if r["correct"] is not None]
print(f"\n可归因样本正确率: {sum(r['correct'] for r in judged)}/{len(judged)}")
