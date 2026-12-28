#!/usr/bin/env python3
"""#8 跨数据库独立外部验证。

训练集：BV-BRC 全量 9412 株（graph/linear presence + 33 抗生素 R/S）。
外部集：Liverpool 762 临床株，disk diffusion S/I/R，剔除 I 后 R=1/S=0。
Liverpool 完全不参与训练或调参，阈值固定 0.5。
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
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    average_precision_score,
    balanced_accuracy_score,
    confusion_matrix,
    f1_score,
    roc_auc_score,
)

BASE = _ROOT
OUT = BASE / "data/05_results/wp10_extension"
N_NODES = 22319

# 8 disk antibiotics that match our columns (lowercase)
TARGET_ABS = [
    "amoxicillin/clavulanic acid",
    "ampicillin",
    "cefoxitin",
    "ciprofloxacin",
    "ertapenem",
    "gentamicin",
    "meropenem",
    "piperacillin/tazobactam",
]

# ---------- load BV-BRC training cohort ----------
with open(BASE / "data/04_external/bvbrc/full_cohort.csv") as fh:
    train_gids = [r["genome_id"] for r in csv.DictReader(fh)]

pheno = {}
with open(BASE / "data/04_external/bvbrc/phenotype_matrix.csv") as fh:
    reader = csv.DictReader(fh)
    for r in reader:
        pheno[r["genome_id"]] = r

Xg_tr = np.zeros((len(train_gids), N_NODES), dtype=np.uint8)
Xl_tr = np.zeros((len(train_gids), N_NODES), dtype=np.uint8)
for i, gid in enumerate(train_gids):
    e = np.load(BASE / f"data/04_external/full_evidence/{gid}.npz")
    Xg_tr[i] = (e["g_reads"] > 0).astype(np.uint8)
    Xl_tr[i] = (e["l_reads"] > 0).astype(np.uint8)
print(f"loaded training evidence: {len(train_gids)} genomes", flush=True)

# ---------- load Liverpool external labels ----------
liv = pd.read_csv(
    BASE / "data/06_external/liverpool/meta_data_bv_brc_format.txt", sep="\t"
)
disk = liv[liv.laboratory_typing_method == "Disk diffusion"].copy()
disk["ab_key"] = disk.antibiotic.str.lower()
disk = disk[disk.ab_key.isin(TARGET_ABS)]

# internal CV reference
cv = pd.read_csv(OUT / "paired_diffs_detail.csv") if (OUT / "paired_diffs_detail.csv").exists() else None
cv_full = pd.read_csv(BASE / "data/05_results/wp4_full/full_grouped_cv.csv")

rows = []
detail_probs = {}
for ab in TARGET_ABS:
    # --- train on BV-BRC ---
    ytr = np.array([pheno[g][ab].strip() for g in train_gids])
    valid = np.isin(ytr, ["0", "1"])
    ytr_v = ytr[valid].astype(int)
    models = {}
    for vname, X in [("graph", Xg_tr[valid]), ("linear", Xl_tr[valid])]:
        clf = LogisticRegression(max_iter=2000, class_weight="balanced", C=1.0)
        clf.fit(X, ytr_v)
        models[vname] = clf

    # --- external Liverpool labels ---
    sub = disk[disk.ab_key == ab].set_index("genome_id")
    ext_gids, yext = [], []
    for gid, r in sub.iterrows():
        ph = r.resistant_phenotype.strip()
        if ph in ("R", "S"):
            ext_gids.append(gid)
            yext.append(1 if ph == "R" else 0)
    yext = np.array(yext)

    for vname in ["graph", "linear"]:
        Xext = np.zeros((len(ext_gids), N_NODES), dtype=np.uint8)
        for i, gid in enumerate(ext_gids):
            ep = BASE / f"data/06_external/liverpool/evidence/{gid}.npz"
            e = np.load(ep)
            key = "g_reads" if vname == "graph" else "l_reads"
            Xext[i] = (e[key] > 0).astype(np.uint8)
        probs = models[vname].predict_proba(Xext)[:, 1]
        preds = (probs >= 0.5).astype(int)
        tn, fp, fn, tp = confusion_matrix(yext, preds, labels=[0, 1]).ravel()
        sens = tp / max(tp + fn, 1)
        spec = tn / max(tn + fp, 1)
        rec = {
            "antibiotic": ab,
            "view": vname,
            "n_ext": len(yext),
            "n_R_ext": int(yext.sum()),
            "auroc": roc_auc_score(yext, probs),
            "auprc": average_precision_score(yext, probs),
            "f1": f1_score(yext, preds),
            "balanced_accuracy": balanced_accuracy_score(yext, preds),
            "sensitivity": sens,
            "specificity": spec,
        }
        # internal CV reference for same antibiotic/view
        ref = cv_full[(cv_full.antibiotic == ab) & (cv_full.view == vname)]
        if len(ref):
            rec["internal_auroc"] = float(ref.auroc.iloc[0])
            rec["internal_auprc"] = float(ref.auprc.iloc[0])
        rows.append(rec)
        detail_probs[f"{ab}|{vname}"] = {
            "gids": ext_gids, "y": yext.tolist(), "probs": probs.tolist(),
        }
    print(f"done {ab}: n={len(yext)} R={int(yext.sum())}", flush=True)

res = pd.DataFrame(rows)
res.to_csv(OUT / "external_validation.csv", index=False)
with open(OUT / "external_validation.json", "w") as fh:
    json.dump(rows, fh, indent=2)
with open(OUT / "external_validation_probs.json", "w") as fh:
    json.dump(detail_probs, fh)

# summary
print("\n=== External validation (Liverpool) ===")
for vname in ["graph", "linear"]:
    s = res[res.view == vname]
    print(f"\n{vname}: mean AUROC={s.auroc.mean():.3f} AUPRC={s.auprc.mean():.3f} "
          f"balancedAcc={s.balanced_accuracy.mean():.3f}")
print("\n", res[["antibiotic", "view", "n_ext", "n_R_ext", "auroc", "auprc",
                 "balanced_accuracy", "internal_auprc"]].to_string(index=False))
