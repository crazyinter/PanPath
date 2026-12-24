#!/usr/bin/env python3
"""加载图/线性节点证据，构建 AST 预测特征矩阵并统计覆盖。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable project root ---

import csv
from pathlib import Path

import numpy as np

ROOT = (_WORK / "panpath_anchor")
G = _ROOT
N_NODES = 22319
ABS = ["ciprofloxacin", "ceftazidime", "gentamicin", "ampicillin",
       "trimethoprim/sulfamethoxazole", "meropenem"]

# 读完整表型矩阵
pheno = {}
with open(G / "data/04_external/bvbrc/phenotype_matrix.csv") as fh:
    reader = csv.DictReader(fh)
    for row in reader:
        pheno[row["genome_id"]] = row

with open(G / "data/04_external/bvbrc/pilot_cohort.csv") as fh:
    gids = [r["genome_id"] for r in csv.DictReader(fh)]

n = len(gids)
Xg_pres = np.zeros((n, N_NODES), dtype=np.uint8)
Xg_sup = np.zeros((n, N_NODES), dtype=np.float32)
Xl_pres = np.zeros((n, N_NODES), dtype=np.uint8)
Xl_sup = np.zeros((n, N_NODES), dtype=np.float32)
Y = np.full((n, len(ABS)), np.nan, dtype=np.float32)

g_nodes, l_nodes = [], []
for i, gid in enumerate(gids):
    ge = np.load(ROOT / f"pilot/{gid}/node_evidence_minimap.npz")
    le = np.load(ROOT / f"pilot/{gid}/node_evidence_linear.npz")
    gr, lr = ge["node_reads"], le["node_reads"]
    gtot, ltot = gr.sum(), lr.sum()
    Xg_pres[i] = (gr > 0).astype(np.uint8)
    Xl_pres[i] = (lr > 0).astype(np.uint8)
    Xg_sup[i] = gr / max(gtot, 1)
    Xl_sup[i] = lr / max(ltot, 1)
    g_nodes.append(int((gr > 0).sum()))
    l_nodes.append(int((lr > 0).sum()))
    prow = pheno[gid]
    for j, ab in enumerate(ABS):
        v = prow[ab].strip()
        if v in ("0", "1"):
            Y[i, j] = float(v)

np.savez(G / "data/04_external/bvbrc/ast_features.npz",
         Xg_pres=Xg_pres, Xg_sup=Xg_sup, Xl_pres=Xl_pres, Xl_sup=Xl_sup,
         Y=Y, gids=np.array(gids), abs_names=np.array(ABS))

print(f"samples={n} nodes={N_NODES}")
print(f"graph  nodes/genome: mean={np.mean(g_nodes):.1f} median={np.median(g_nodes):.0f}")
print(f"linear nodes/genome: mean={np.mean(l_nodes):.1f} median={np.median(l_nodes):.0f}")
print(f"graph unique nodes hit: {int((Xg_pres.sum(0) > 0).sum())}")
print(f"linear unique nodes hit: {int((Xl_pres.sum(0) > 0).sum())}")
print("\nlabel counts per antibiotic (R/S):")
for j, ab in enumerate(ABS):
    y = Y[:, j]
    r = int(np.nansum(y == 1)); s = int(np.nansum(y == 0))
    print(f"  {ab:35s} R={r:3d} S={s:3d} NA={n-r-s:3d}")
