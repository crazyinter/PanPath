#!/usr/bin/env python3
"""WP17 shuffled-label 阴性对照（固定子集 + 稀疏高效版）。

在按 ST 分组 CV 中，把每个训练折标签随机置换（保持正负数量），测试折标签
保持真实。阴性对照在固定 1,500 株平衡子集上进行（seed=77），标签随机化
重复 3 次。预期 shuffled AUROC 接近 0.5、AUPRC 接近阳性率。特征用 CSR，
LR 用 liblinear。
"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold

BASE = _ROOT
OUT = BASE / "data/05_results/wp17_controls"
OUT.mkdir(parents=True, exist_ok=True)
N_NODES = 22319
SUBSET_N = 1500
TARGET_ABS = ["ciprofloxacin", "gentamicin", "ceftazidime", "ampicillin",
              "meropenem", "trimethoprim/sulfamethoxazole", "tetracycline",
              "amoxicillin/clavulanic acid"]
N_SHUFF = 3
rng = np.random.default_rng(77)

with open(BASE / "data/04_external/bvbrc/full_cohort.csv") as fh:
    all_gids = [r["genome_id"] for r in csv.DictReader(fh)]
pheno = {}
with open(BASE / "data/04_external/bvbrc/phenotype_matrix.csv") as fh:
    for r in csv.DictReader(fh):
        pheno[r["genome_id"]] = r
st_map = {}
with open(BASE / "data/04_external/bvbrc/full_mlst.csv") as fh:
    for r in csv.DictReader(fh):
        st_map[r["genome_id"]] = r["st"]

# 固定子集
sub_idx = rng.choice(len(all_gids), size=SUBSET_N, replace=False)
gids = [all_gids[i] for i in np.sort(sub_idx)]
print(f"子集 {len(gids)} 株")

# 稀疏 presence
g_rows, g_cols, l_rows, l_cols = [], [], [], []
for i, gid in enumerate(gids):
    e = np.load(BASE / f"data/04_external/full_evidence/{gid}.npz")
    gn = np.flatnonzero(e["g_reads"] > 0)
    ln = np.flatnonzero(e["l_reads"] > 0)
    g_rows.extend([i] * len(gn)); g_cols.extend(gn.tolist())
    l_rows.extend([i] * len(ln)); l_cols.extend(ln.tolist())
Xg = csr_matrix((np.ones(len(g_rows), dtype=np.uint8),
                (np.array(g_rows), np.array(g_cols))),
               shape=(len(gids), N_NODES))
Xl = csr_matrix((np.ones(len(l_rows), dtype=np.uint8),
                (np.array(l_rows), np.array(l_cols))),
               shape=(len(gids), N_NODES))
print("sparse evidence built", flush=True)

groups = np.array([st_map.get(g, "NA") if st_map.get(g, "NA") != "NA" else f"NA_{g}"
                   for g in gids])
sgkf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=20261218)


def make_clf():
    return LogisticRegression(solver="liblinear", class_weight="balanced",
                              C=1.0, max_iter=500)


out_rows = []
for ab in TARGET_ABS:
    y = np.array([pheno[g][ab].strip() for g in gids])
    valid = np.isin(y, ["0", "1"])
    yv = y[valid].astype(int)
    gv = groups[valid]

    def run_cv(X, shuffle):
        oof = np.zeros(len(yv))
        for tr, te in sgkf.split(X, yv, gv):
            ytr = yv[tr].copy()
            if shuffle:
                rng.shuffle(ytr)
            clf = make_clf()
            clf.fit(X[tr], ytr)
            oof[te] = clf.predict_proba(X[te])[:, 1]
        return oof

    for vname, X in [("graph", Xg[valid]), ("linear", Xl[valid])]:
        real_oof = run_cv(X, False)
        sh_auroc, sh_auprc = [], []
        for _ in range(N_SHUFF):
            sh_oof = run_cv(X, True)
            sh_auroc.append(roc_auc_score(yv, sh_oof))
            sh_auprc.append(average_precision_score(yv, sh_oof))
        out_rows.append({
            "antibiotic": ab, "view": vname, "n": int(valid.sum()),
            "real_auroc": roc_auc_score(yv, real_oof),
            "real_auprc": average_precision_score(yv, real_oof),
            "shuffled_auroc_mean": float(np.mean(sh_auroc)),
            "shuffled_auprc_mean": float(np.mean(sh_auprc)),
            "shuffled_auroc_sd": float(np.std(sh_auroc)),
            "positive_rate": float(yv.mean()),
        })
    print(f"done {ab}", flush=True)

with open(OUT / "shuffled_label_control.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
    w.writeheader(); w.writerows(out_rows)

print("\n=== graph: real vs shuffled ===")
for r in [x for x in out_rows if x["view"] == "graph"]:
    print(f"{r['antibiotic'][:22]:22} real AUROC={r['real_auroc']:.3f} "
          f"shuffled={r['shuffled_auroc_mean']:.3f} | real AUPRC={r['real_auprc']:.3f} "
          f"shuffled={r['shuffled_auprc_mean']:.3f} posRate={r['positive_rate']:.3f}")
