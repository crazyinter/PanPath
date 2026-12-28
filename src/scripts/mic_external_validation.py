"""External validation on MIC-derived labels (secondary analysis).

Same protocol as external_validation.py: train LR on the full BV-BRC cohort,
then evaluate on Liverpool isolates whose agar-dilution MICs were converted to
R/S with EUCAST v15.0 breakpoints. Liverpool never participates in training;
the decision threshold is fixed at 0.5.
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

# ---------- load BV-BRC training cohort ----------
with open(BASE / "data/04_external/bvbrc/full_cohort.csv") as fh:
    train_gids = [r["genome_id"] for r in csv.DictReader(fh)]

pheno = {}
with open(BASE / "data/04_external/bvbrc/phenotype_matrix.csv") as fh:
    for r in csv.DictReader(fh):
        pheno[r["genome_id"]] = r

Xg_tr = np.zeros((len(train_gids), N_NODES), dtype=np.uint8)
Xl_tr = np.zeros((len(train_gids), N_NODES), dtype=np.uint8)
for i, gid in enumerate(train_gids):
    e = np.load(BASE / f"data/04_external/full_evidence/{gid}.npz")
    Xg_tr[i] = (e["g_reads"] > 0).astype(np.uint8)
    Xl_tr[i] = (e["l_reads"] > 0).astype(np.uint8)
print(f"loaded training evidence: {len(train_gids)} genomes", flush=True)

# ---------- MIC-derived external labels ----------
mic_labels = pd.read_csv(OUT / "mic_rs_labels.csv")
cv_full = pd.read_csv(BASE / "data/05_results/wp4_full/full_grouped_cv.csv")

rows = []
for our_col in mic_labels.our_column.unique():
    # --- train on BV-BRC ---
    ytr = np.array([pheno[g][our_col].strip() for g in train_gids])
    valid = np.isin(ytr, ["0", "1"])
    ytr_v = ytr[valid].astype(int)
    models = {}
    for vname, X in [("graph", Xg_tr[valid]), ("linear", Xl_tr[valid])]:
        clf = LogisticRegression(max_iter=2000, class_weight="balanced", C=1.0)
        clf.fit(X, ytr_v)
        models[vname] = clf

    # --- external labels ---
    sub = mic_labels[mic_labels.our_column == our_col].set_index("genome_id")
    ext_gids = list(sub.index)
    yext = sub.label.to_numpy().astype(int)

    for vname in ["graph", "linear"]:
        Xext = np.zeros((len(ext_gids), N_NODES), dtype=np.uint8)
        for i, gid in enumerate(ext_gids):
            e = np.load(BASE / f"data/06_external/liverpool/evidence/{gid}.npz")
            key = "g_reads" if vname == "graph" else "l_reads"
            Xext[i] = (e[key] > 0).astype(np.uint8)
        probs = models[vname].predict_proba(Xext)[:, 1]
        preds = (probs >= 0.5).astype(int)
        tn, fp, fn, tp = confusion_matrix(yext, preds, labels=[0, 1]).ravel()
        rec = {
            "antibiotic": our_col,
            "view": vname,
            "label_source": "MIC_EUCAST",
            "n_ext": len(yext),
            "n_R_ext": int(yext.sum()),
            "auroc": roc_auc_score(yext, probs),
            "auprc": average_precision_score(yext, probs),
            "f1": f1_score(yext, preds),
            "balanced_accuracy": balanced_accuracy_score(yext, preds),
            "sensitivity": tp / max(tp + fn, 1),
            "specificity": tn / max(tn + fp, 1),
        }
        ref = cv_full[(cv_full.antibiotic == our_col) & (cv_full.view == vname)]
        if len(ref):
            rec["internal_auroc"] = float(ref.auroc.iloc[0])
            rec["internal_auprc"] = float(ref.auprc.iloc[0])
        rows.append(rec)
    print(f"done {our_col}: n={len(yext)} R={int(yext.sum())}", flush=True)

res = pd.DataFrame(rows)
res.to_csv(OUT / "mic_external_validation.csv", index=False)
with open(OUT / "mic_external_validation.json", "w") as fh:
    json.dump(rows, fh, indent=2)

print("\n=== MIC-derived external validation (Liverpool) ===")
for vname in ["graph", "linear"]:
    s = res[res.view == vname]
    print(f"{vname}: mean AUROC={s.auroc.mean():.3f} AUPRC={s.auprc.mean():.3f} "
          f"balancedAcc={s.balanced_accuracy.mean():.3f}")
print("\n", res[["antibiotic", "view", "n_ext", "n_R_ext", "auroc", "auprc",
                 "balanced_accuracy", "internal_auprc"]].to_string(index=False))
