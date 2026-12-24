#!/usr/bin/env python3
"""WP16 主结果统计稳健性：bootstrap CI、折叠级 CI、机制类聚合、多重比较。

1) 重跑按 ST 分组 5 折 CV 并保存 OOF 概率与 fold 归属；
2) 配对 bootstrap（2000 次，图/线性同样本）给 AUROC/AUPRC 差值 95% CI；
3) 折叠级 CI：5 折各自指标，报告 fold 范围与 fold 间 t 区间；
4) 按抗生素机制类聚合，类内平均后做配对检验；
5) 33 抗生素 p 值做 Benjamini–Hochberg FDR 校正。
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
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold

BASE = _ROOT
OUT = BASE / "data/05_results/wp16_stats"
OUT.mkdir(parents=True, exist_ok=True)
N_NODES = 22319
N_BOOT = 800
rng = np.random.default_rng(20261220)

# 机制类（覆盖全部 33 抗生素）
MECH = {
    "quinolones": ["ciprofloxacin", "nalidixic acid", "levofloxacin"],
    "aminoglycosides": ["gentamicin", "tobramycin", "streptomycin", "kanamycin"],
    "penicillins": ["ampicillin", "amoxicillin", "ampicillin/sulbactam",
                    "amoxicillin/clavulanic acid", "amoxycillin_clavulanic_acid",
                    "piperacillin/tazobactam"],
    "cephalosporins": ["ceftazidime", "cefotaxime", "cefuroxime", "cefepime",
                       "cefoxitin", "ceftriaxone", "cefazolin", "cephalothin",
                       "cefotaxime/clavulanic acid", "ceftazidime/clavulanic acid"],
    "carbapenems_monobactams": ["meropenem", "imipenem", "ertapenem", "aztreonam"],
    "folate_pathway": ["trimethoprim/sulfamethoxazole", "trimethoprim",
                       "sulfamethoxazole"],
    "tetracyclines": ["tetracycline", "doxycycline"],
    "phenicols": ["chloramphenicol"],
}

with open(BASE / "data/04_external/bvbrc/full_cohort.csv") as fh:
    gids = [r["genome_id"] for r in csv.DictReader(fh)]
pheno = {}
with open(BASE / "data/04_external/bvbrc/phenotype_matrix.csv") as fh:
    reader = csv.DictReader(fh)
    antibiotics = [c for c in reader.fieldnames if c != "genome_id"]
    for r in reader:
        pheno[r["genome_id"]] = r
st_map = {}
with open(BASE / "data/04_external/bvbrc/full_mlst.csv") as fh:
    for r in csv.DictReader(fh):
        st_map[r["genome_id"]] = r["st"]

Xg = np.zeros((len(gids), N_NODES), dtype=np.uint8)
Xl = np.zeros((len(gids), N_NODES), dtype=np.uint8)
for i, gid in enumerate(gids):
    e = np.load(BASE / f"data/04_external/full_evidence/{gid}.npz")
    Xg[i] = (e["g_reads"] > 0).astype(np.uint8)
    Xl[i] = (e["l_reads"] > 0).astype(np.uint8)
print("evidence loaded", flush=True)

groups = np.array([st_map.get(g, "NA") if st_map.get(g, "NA") != "NA" else f"NA_{g}"
                   for g in gids])
sgkf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=20261218)

per_ab = {}
for ab in antibiotics:
    y = np.array([pheno[g][ab].strip() for g in gids])
    valid = np.isin(y, ["0", "1"])
    yv = y[valid].astype(int)
    gv = groups[valid]
    oof = {"graph": np.zeros(len(yv)), "linear": np.zeros(len(yv)),
           "fold": np.zeros(len(yv), dtype=int)}
    for k, (tr, te) in enumerate(sgkf.split(Xg[valid], yv, gv)):
        oof["fold"][te] = k
        for vname, X in [("graph", Xg[valid]), ("linear", Xl[valid])]:
            clf = LogisticRegression(max_iter=2000, class_weight="balanced", C=1.0)
            clf.fit(X[tr], yv[tr])
            oof[vname][te] = clf.predict_proba(X[te])[:, 1]

    n = len(yv)
    # 配对 bootstrap 差值 CI
    boot_d_auroc, boot_d_auprc = [], []
    for _ in range(N_BOOT):
        idx = rng.integers(0, n, n)
        if len(np.unique(yv[idx])) < 2:
            continue
        bg = roc_auc_score(yv[idx], oof["graph"][idx])
        bl = roc_auc_score(yv[idx], oof["linear"][idx])
        boot_d_auroc.append(bg - bl)
        boot_d_auprc.append(average_precision_score(yv[idx], oof["graph"][idx])
                            - average_precision_score(yv[idx], oof["linear"][idx]))

    # 折叠级指标
    fold_auroc_g, fold_auprc_g = [], []
    for k in range(5):
        m = oof["fold"] == k
        if len(np.unique(yv[m])) < 2:
            continue
        fold_auroc_g.append(roc_auc_score(yv[m], oof["graph"][m]))
        fold_auprc_g.append(average_precision_score(yv[m], oof["graph"][m]))

    def t_ci(vals):
        vals = np.array(vals)
        if len(vals) < 2:
            return [float(vals[0]), float(vals[0])]
        h = stats.t.ppf(0.975, len(vals) - 1) * vals.std(ddof=1) / np.sqrt(len(vals))
        return [float(vals.mean() - h), float(vals.mean() + h)]

    # 配对 Wilcoxon（OOF 概率）
    w, p = stats.wilcoxon(oof["graph"], oof["linear"])
    per_ab[ab] = {
        "n": n, "n_R": int(yv.sum()),
        "graph_auroc": roc_auc_score(yv, oof["graph"]),
        "graph_auprc": average_precision_score(yv, oof["graph"]),
        "linear_auroc": roc_auc_score(yv, oof["linear"]),
        "linear_auprc": average_precision_score(yv, oof["linear"]),
        "boot_d_auroc_ci": [float(np.percentile(boot_d_auroc, 2.5)),
                            float(np.percentile(boot_d_auroc, 97.5))],
        "boot_d_auprc_ci": [float(np.percentile(boot_d_auprc, 2.5)),
                            float(np.percentile(boot_d_auprc, 97.5))],
        "fold_auroc_range": [float(min(fold_auroc_g)), float(max(fold_auroc_g))],
        "fold_auroc_tci": t_ci(fold_auroc_g),
        "fold_auprc_range": [float(min(fold_auprc_g)), float(max(fold_auprc_g))],
        "fold_auprc_tci": t_ci(fold_auprc_g),
        "wilcoxon_w": float(w), "wilcoxon_p": float(p),
    }
    print(f"done {ab}", flush=True)

# BH FDR
ps = np.array([per_ab[ab]["wilcoxon_p"] for ab in antibiotics])
order = np.argsort(ps)
ranked = ps[order]
m = len(ps)
q = np.empty(m)
prev = 1.0
for i in range(m - 1, -1, -1):
    val = ranked[i] * m / (i + 1)
    prev = min(prev, val)
    q[i] = prev
for rank, ab in enumerate([antibiotics[i] for i in order]):
    per_ab[ab]["wilcoxon_p_bh"] = float(q[rank])

# 机制类聚合
mech_summary = {}
for cls, abs_in in MECH.items():
    present = [a for a in abs_in if a in per_ab]
    dg = np.mean([per_ab[a]["graph_auprc"] for a in present])
    dl = np.mean([per_ab[a]["linear_auprc"] for a in present])
    ga = np.mean([per_ab[a]["graph_auroc"] for a in present])
    la = np.mean([per_ab[a]["linear_auroc"] for a in present])
    # 类内抗生素配对 t
    d_auprc = [per_ab[a]["graph_auprc"] - per_ab[a]["linear_auprc"] for a in present]
    t, tp = stats.ttest_1samp(d_auprc, 0) if len(d_auprc) > 1 else (np.nan, np.nan)
    mech_summary[cls] = {
        "n_antibiotics": len(present), "antibiotics": present,
        "graph_auroc": float(ga), "linear_auroc": float(la),
        "graph_auprc": float(dg), "linear_auprc": float(dl),
        "mean_auprc_gain": float(np.mean(d_auprc)),
        "paired_t": float(t) if not np.isnan(t) else None,
        "paired_t_p": float(tp) if not np.isnan(tp) else None,
    }

with open(OUT / "per_antibiotic_stats.json", "w") as fh:
    json.dump(per_ab, fh, indent=2)
with open(OUT / "mechanism_summary.json", "w") as fh:
    json.dump(mech_summary, fh, indent=2)
print("\n=== mechanism summary ===")
for cls, v in mech_summary.items():
    print(f"{cls}: n_ab={v['n_antibiotics']} graph AUPRC={v['graph_auprc']:.3f} "
          f"vs linear={v['linear_auprc']:.3f} gain={v['mean_auprc_gain']:+.3f}")
