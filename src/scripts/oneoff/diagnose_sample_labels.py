"""诊断：从缓存加载 genome→node，逐基因组统计每列 ==1 节点数，定位样本级全阳性原因。"""
from __future__ import annotations
# --- portable work root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[3])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable work root ---

import json
import pickle
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
FEAT = ROOT / "data/03_processed/features_308"
CACHE = (_WORK / "panpath_anchor/pathB_cache")

lab = np.load(FEAT / "functional_labels.npy")
names = json.load(open(FEAT / "functional_label_names.json"))
genome_nodes = pickle.load(open(CACHE / "genome_nodes.pkl", "rb"))

# 单株细节
g = "GCF_051521945.1"
nodes = np.array(genome_nodes[g])
print(f"=== {g} 真实节点 {len(nodes)} ===")
sub = lab[nodes]
for j, nm in enumerate(names):
    n1 = int((sub[:, j] == 1).sum())
    n0 = int((sub[:, j] == 0).sum())
    nm1 = int((sub[:, j] == -1).sum())
    print(f"{j:2d} {nm:28s} ==1:{n1:5d}  0:{n0:5d}  -1:{nm1:5d}")

# 全 308 株：每基因组每类 ==1 节点数的分布
print("\n=== 每基因组内 ==1 节点数：min/median/max ===")
allg = sorted(genome_nodes)
arr = np.zeros((len(allg), lab.shape[1]), dtype=int)
for gi, gg in enumerate(allg):
    arr[gi] = (lab[np.array(genome_nodes[gg])] == 1).sum(axis=0)
for j, nm in enumerate(names):
    col = arr[:, j]
    print(f"{j:2d} {nm:28s} min={col.min():4d} med={int(np.median(col)):4d} "
          f"max={col.max():4d} #genome_with>=1={int((col>=1).sum()):4d}")
