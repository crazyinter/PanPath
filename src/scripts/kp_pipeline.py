#!/usr/bin/env python3
"""KP 第二物种全链路：wgsim 生成 reads、minimap2 图锚定、图 vs persistent 核心
对照的按 ST 分组 CV。

图视图用全部 33,687 节点 presence；线性视图用 4,243 个 persistent 节点，
规模对应单株核心参考。10 个抗生素，报告 AUROC/AUPRC/F1/平衡准确率。
"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable project root ---

import csv
import gzip
import json
import shutil
import subprocess
import time
from pathlib import Path

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (average_precision_score, balanced_accuracy_score,
                             f1_score, roc_auc_score)
from sklearn.model_selection import StratifiedGroupKFold

BASE = _ROOT
FASTA_DIR = BASE / "data/07_kpneumoniae/fasta"
EVID = BASE / "data/07_kpneumoniae/evidence"
WORK = (_WORK / "kp_work")
G_MMI = str(_WORK / "kp_anchor/node_rep.mmi")
WGSIM = "/usr/bin/wgsim"
MM = "/root/miniforge3/envs/panpath-graph/bin/minimap2"
N_NODES = 33687
N_PAIRS = 300000

EVID.mkdir(parents=True, exist_ok=True)
WORK.mkdir(parents=True, exist_ok=True)

with open(BASE / "data/07_kpneumoniae/kp_cohort.csv") as fh:
    gids = [r["genome_id"] for r in csv.DictReader(fh)]

# 节点 partition
node_part = {}
with gzip.open(BASE / "data/07_kpneumoniae/anchor/anchor_mapping.csv.gz", "rt") as fh:
    for r in csv.DictReader(fh):
        node_part[int(r["node"])] = r["partition"]
persistent_nodes = np.array([n for n in range(N_NODES)
                             if node_part.get(n) == "persistent"])
print(f"persistent 核心节点: {len(persistent_nodes)}")

# ST
st_map = {}
with open(BASE / "data/07_kpneumoniae/kp_mlst.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        # 列: file  scheme  ST  ...
        pass
# mlst 默认无表头，列顺序 file, scheme, ST, gapA...
with open(BASE / "data/07_kpneumoniae/kp_mlst.tsv") as fh:
    for line in fh:
        p = line.rstrip("\n").split("\t")
        gid = Path(p[0]).stem
        st_map[gid] = p[2]


def parse_paf(stdout):
    best = {}
    for line in stdout.splitlines():
        p = line.split("\t")
        q = p[0]
        matches = int(p[9])
        if q not in best or matches > best[q][1]:
            best[q] = (p[5], matches)
    reads = np.zeros(N_NODES, dtype=np.int32)
    for q, (target, matches) in best.items():
        reads[int(target.replace("node_", ""))] += 1
    return reads


def build_evidence(gid):
    out = EVID / f"{gid}.npz"
    if out.exists():
        return
    gdir = WORK / gid
    gdir.mkdir(parents=True, exist_ok=True)
    r1 = gdir / "R1.fastq"
    try:
        subprocess.run([WGSIM, "-e", "0.01", "-d", "350", "-1", "150", "-2", "150",
                        "-N", str(N_PAIRS), str(FASTA_DIR / f"{gid}.fasta"),
                        str(r1), "/dev/null"], capture_output=True, text=True)
        gp = subprocess.run([MM, "-t", "2", "-N", "30", "--secondary=yes",
                             G_MMI, str(r1)], capture_output=True, text=True)
        reads = parse_paf(gp.stdout)
        np.savez(out, g_reads=reads)
    finally:
        shutil.rmtree(gdir, ignore_errors=True)


t0 = time.time()
for i, gid in enumerate(gids):
    build_evidence(gid)
    if (i + 1) % 50 == 0:
        print(f"evidence {i+1}/{len(gids)} elapsed={time.time()-t0:.0f}s", flush=True)
print("evidence 完成")

# 组装特征矩阵
Xg = np.zeros((len(gids), N_NODES), dtype=np.uint8)
for i, gid in enumerate(gids):
    Xg[i] = (np.load(EVID / f"{gid}.npz")["g_reads"] > 0).astype(np.uint8)
Xl = Xg[:, persistent_nodes]
print(f"X_graph {Xg.shape}，X_linear {Xl.shape}")

# 表型
pheno = {}
with open(BASE / "data/07_kpneumoniae/kp_phenotype_matrix.csv") as fh:
    reader = csv.DictReader(fh)
    antibiotics = [c for c in reader.fieldnames if c != "genome_id"]
    for r in reader:
        pheno[r["genome_id"]] = r

groups = np.array([st_map.get(g, f"NA_{g}") for g in gids])
sgkf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=20261218)

summary = []
for ab in antibiotics:
    y = np.array([pheno[g][ab].strip() for g in gids])
    valid = np.isin(y, ["0", "1"])
    if valid.sum() < 30 or len(np.unique(y[valid])) < 2:
        continue
    yv = y[valid].astype(int)
    gv = groups[valid]
    row = {"antibiotic": ab, "n": int(valid.sum()), "n_R": int(yv.sum())}
    for vname, X in [("graph", Xg[valid]), ("linear", Xl[valid])]:
        oof = np.zeros(len(yv))
        pred = np.zeros(len(yv), dtype=int)
        for tr, te in sgkf.split(X, yv, gv):
            clf = LogisticRegression(max_iter=2000, class_weight="balanced", C=1.0)
            clf.fit(X[tr], yv[tr])
            p = clf.predict_proba(X[te])[:, 1]
            oof[te] = p
            pred[te] = (p >= 0.5).astype(int)
        row[f"{vname}_auroc"] = roc_auc_score(yv, oof)
        row[f"{vname}_auprc"] = average_precision_score(yv, oof)
        row[f"{vname}_f1"] = f1_score(yv, pred)
        row[f"{vname}_balacc"] = balanced_accuracy_score(yv, pred)
    summary.append(row)
    print(f"{ab[:28]:28} n={row['n']:3} graph AUPRC={row['graph_auprc']:.3f} "
          f"linear={row['linear_auprc']:.3f}", flush=True)

with open(BASE / "data/07_kpneumoniae/kp_cv_summary.json", "w") as fh:
    json.dump(summary, fh, indent=2)

def mean(k):
    return float(np.mean([r[k] for r in summary]))

print("\n=== 均值 ===")
for v in ["graph", "linear"]:
    print(f"{v:7} AUROC={mean(v+'_auroc'):.3f} AUPRC={mean(v+'_auprc'):.3f} "
          f"F1={mean(v+'_f1'):.3f} balAcc={mean(v+'_balacc'):.3f}")
