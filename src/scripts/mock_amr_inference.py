#!/usr/bin/env python3
"""双层临床决策：Layer A 群落耐药表型预测，Layer B f_est决定能否归因于大肠杆菌。"""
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
N = 22319
ABS = ["ciprofloxacin", "ceftazidime", "gentamicin", "ampicillin",
       "trimethoprim/sulfamethoxazole", "meropenem"]
DET_LIMIT = 0.003  # 检测限，介于阴性0.0005与0.1%阳性0.0015之间

with open(P / "data/04_external/bvbrc/pilot_cohort.csv") as fh:
    target = next(r for r in csv.DictReader(fh) if r["genome_id"] == "562.100023")
true_lab = {ab: target[ab] for ab in ABS}

with open(P / "data/04_external/bvbrc/full_cohort.csv") as fh:
    gids = [r["genome_id"] for r in csv.DictReader(fh)]
pheno = {}
with open(P / "data/04_external/bvbrc/phenotype_matrix.csv") as fh:
    for r in csv.DictReader(fh):
        pheno[r["genome_id"]] = r
Xg = np.zeros((len(gids), N), dtype=np.uint8)
for i, g in enumerate(gids):
    Xg[i] = (np.load(P / f"data/04_external/full_evidence/{g}.npz")["g_reads"] > 0)
models = {}
for ab in ABS:
    y = np.array([pheno[g][ab] for g in gids])
    valid = np.isin(y, ["0", "1"])
    models[ab] = LogisticRegression(max_iter=2000, class_weight="balanced").fit(
        Xg[valid], y[valid].astype(int))

frac = json.load(open(W6 / "fractional_attribution.json"))
rows = []
for tag in sorted(frac):
    f_est = frac[tag]["f_est"]
    detected = f_est > DET_LIMIT
    raw = (np.load(P / f"data/04_external/mock_evidence/{tag}.npz")["g_reads"] > 0)
    for ab in ABS:
        p = float(models[ab].predict_proba(raw.reshape(1, -1))[0, 1])
        pred_R = p >= 0.5
        if detected:
            call = "R" if pred_R else "S"
            correct = call == true_lab[ab]
            report = f"大肠杆菌检出，表型{call}"
        else:
            call = "未检出"
            correct = None  # 阴性不归因，不计对错
            report = "大肠杆菌未检出，群落耐药基因" + ("阳性" if pred_R else "阴性")
        rows.append({"sample": tag, "f_est": round(f_est, 5), "antibiotic": ab,
                     "true": true_lab[ab], "p_resistome": round(p, 3),
                     "call": call, "correct": correct, "report": report})

json.dump(rows, open(W6 / "mock_amr_inference.json", "w"), indent=2)
for tag in sorted(frac):
    print(f"\n{tag} (f_est={frac[tag]['f_est']:.4f})")
    for r in [x for x in rows if x["sample"] == tag]:
        mark = ("✓" if r["correct"] else "✗") if r["correct"] is not None else "–"
        print(f"  {r['antibiotic']:<38} true={r['true']} p={r['p_resistome']:>5} {mark} {r['report']}")

judged = [r for r in rows if r["correct"] is not None]
print(f"\n可归因样本表型正确率: {sum(r['correct'] for r in judged)}/{len(judged)}")
