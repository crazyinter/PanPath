"""统计 7 个 holdout 上 124 类的正样本分布，确定可评估类别。"""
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
CLEAN = ROOT / "data/03_processed/clean_labels_308"
CACHE = (_WORK / "panpath_anchor/pathB_cache")

HOLDOUTS = ["GCF_051521945.1", "GCF_055393375.1", "GCF_055661385.1",
            "GCF_059719305.1", "GCF_060345225.1", "GCF_988230075.1",
            "GCF_988243485.1"]

genome_nodes = pickle.load(open(CACHE / "genome_nodes.pkl", "rb"))
allg = sorted(genome_nodes)
gidx = {g: i for i, g in enumerate(allg)}
ho_idx = [gidx[g] for g in HOLDOUTS]

amr_y = np.load(CLEAN / "acquired_amr_sample_labels.npy")
vf_y = np.load(CLEAN / "acquired_vf_sample_labels.npy")
amr_names = json.load(open(CLEAN / "acquired_amr_families.json"))
vf_names = json.load(open(CLEAN / "acquired_vf_names.json"))
Y = np.hstack([amr_y, vf_y])
names = amr_names + vf_names
n_amr = len(amr_names)

ho = Y[ho_idx]
pos_per = ho.sum(axis=0)
eval_classes = np.where(pos_per > 0)[0]
print(f"124 类中，在 7 holdout 有正样本的类：{len(eval_classes)}")
print(f"  其中 AMR 类 {int((eval_classes < n_amr).sum())}，"
      f"VF 类 {int((eval_classes >= n_amr).sum())}")
print("\n可评估类（holdout 正样本数）：")
for j in eval_classes:
    tag = "AMR" if j < n_amr else "VF"
    print(f"  [{tag}] {names[j][:50]:50s} pos={int(pos_per[j])}")

# 全 308 训练池里这些类的正样本数
print("\n对应全样本正样本数（训练可用信号）：")
for j in eval_classes:
    print(f"  {names[j][:50]:50s} full_pos={int(Y[:,j].sum())}")
