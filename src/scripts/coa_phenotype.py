#!/usr/bin/env python3
"""COA 归属 + 深度归一化表型推理，与 DLE 29/30 对照。"""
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
W8 = P / "data/05_results/wp8_coa"
EV = P / "data/04_external/mock_evidence"
ABS = ["ciprofloxacin", "ceftazidime", "gentamicin", "ampicillin",
       "trimethoprim/sulfamethoxazole", "meropenem"]
TRAIN_DEPTH = 300_000
TOTAL = 5_000_000
DET_LIMIT = 0.003
ALPHA = 60.0
rng = np.random.default_rng(20261218)

bidx = np.load(W6 / "background_node_index.npz")
bg_species, bg_ident = bidx["bg_species"], bidx["bg_ident"]
specific = bg_species == 0
TRUTH = json.load(open(P / "data/04_external/mock_truth.json"))


def solve_allocation(c, s, lo, hi, target):
    target = min(max(target, float(np.sum(lo))), float(np.sum(hi)))

    def t_of(lam):
        return np.clip(c - 0.5 * lam * s, lo, hi)

    lo_l, hi_l = -1e6, 1e6
    for _ in range(80):
        lam = 0.5 * (lo_l + hi_l)
        if np.sum(t_of(lam)) > target:
            lo_l = lam
        else:
            hi_l = lam
    return t_of(0.5 * (lo_l + hi_l))


def coa_presence(tag):
    d = np.load(EV / f"{tag}.npz")
    g_reads, g_ident = d["g_reads"], d["g_ident"]
    hit = np.where(g_reads > 0)[0]
    sp_reads = float(np.sum(g_reads[specific]))
    f_est = min(sp_reads / TOTAL / 0.3636, 1.0)
    sh = hit[~specific[hit]]
    r = g_reads[sh].astype(float)
    de, db = ALPHA*g_ident[sh], ALPHA*bg_ident[sh]
    mx = np.maximum(de, db)
    p_local = np.exp(de-mx)/(np.exp(de-mx)+np.exp(db-mx))
    t = solve_allocation(r*p_local, np.maximum(r, 1), np.zeros_like(r), r,
                         max(f_est*TOTAL-sp_reads, 0))
    q = np.zeros(22319)
    q[hit[specific[hit]]] = 0.97
    q[sh] = t/np.maximum(r, 1)
    return q, f_est, g_reads


# 标准模型
with open(P/"data/04_external/bvbrc/full_cohort.csv") as fh:
    gids = [r["genome_id"] for r in csv.DictReader(fh)]
pheno = {}
with open(P/"data/04_external/bvbrc/phenotype_matrix.csv") as fh:
    for r in csv.DictReader(fh):
        pheno[r["genome_id"]] = r
Xg = np.zeros((len(gids), 22319), np.uint8)
for i, g in enumerate(gids):
    Xg[i] = np.load(P/f"data/04_external/full_evidence/{g}.npz")["g_reads"] > 0
models = {}
for ab in ABS:
    y = np.array([pheno[g][ab] for g in gids])
    valid = np.isin(y, ["0", "1"])
    models[ab] = LogisticRegression(max_iter=2000, class_weight="balanced").fit(
        Xg[valid], y[valid].astype(int))
print("models ready", flush=True)

rows = []
for tag in sorted(TRUTH, key=lambda t: -TRUTH[t]["ecoli_fraction"]):
    q, f_est, g_reads = coa_presence(tag)
    detected = f_est > DET_LIMIT
    n_eco = max(f_est*TOTAL, 1)
    factor = min(TRAIN_DEPTH/n_eco, 1.0)
    # 用 COA 归属后的有效 reads（q 加权），再深度归一化
    eff = g_reads * q
    norm = rng.binomial(np.round(eff).astype(int), factor) if factor < 1 else np.round(eff).astype(int)
    x = (norm > 0).astype(np.uint8).reshape(1, -1)
    for ab in ABS:
        p = float(models[ab].predict_proba(x)[0, 1])
        tl = pheno["562.100023"][ab]
        correct = int((p >= 0.5) == (tl == "1")) if detected else None
        rows.append({"sample": tag, "antibiotic": ab, "p": round(p, 3),
                     "true": tl, "correct": correct})

json.dump(rows, open(W8/"coa_phenotype.json", "w"), indent=2)
for tag in sorted(TRUTH, key=lambda t: -TRUTH[t]["ecoli_fraction"]):
    s = f"{tag:>14} f={TRUTH[tag]['ecoli_fraction']:.3f} "
    for ab in ABS:
        r = next(x for x in rows if x["sample"] == tag and x["antibiotic"] == ab)
        mk = ("✓" if r["correct"] else "✗") if r["correct"] is not None else "–"
        s += f"{ab[:5]}={r['p']:>5}{mk} "
    print(s)
judged = [r for r in rows if r["correct"] is not None]
print(f"\nCOA 可归因表型正确率: {sum(r['correct'] for r in judged)}/{len(judged)}")
