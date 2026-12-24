"""分析图锚定假阳性节点的 reads 支持与分区特征，判断能否用证据阈值提升 precision。"""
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

node_lab = np.hstack([
    np.load(CLEAN / "acquired_amr_node_labels.npy"),
    np.load(CLEAN / "acquired_vf_node_labels.npy")]).astype(int)
genome_nodes = pickle.load(open(CACHE / "genome_nodes.pkl", "rb"))
anchor = pickle.load(open(CACHE / "holdout_anchor_evidence.pkl", "rb"))
node_reads_all = anchor["node_reads"]

true_reads, extra_reads = [], []
for g in HOLDOUTS:
    true = set(genome_nodes[g])
    for n, r in node_reads_all[g].items():
        # 只看带功能标签的节点（它们才会进入表型 OR）
        if node_lab[n].sum() == 0:
            continue
        (true_reads if n in true else extra_reads).append(r)

true_reads, extra_reads = np.array(true_reads), np.array(extra_reads)
print(f"带标签的真阳性节点 {len(true_reads)}，假阳性节点 {len(extra_reads)}")
print(f"\n真阳性 reads 支持：min={true_reads.min()} p25={np.percentile(true_reads,25):.0f} "
      f"med={np.median(true_reads):.0f} p75={np.percentile(true_reads,75):.0f} max={true_reads.max()}")
print(f"假阳性 reads 支持：min={extra_reads.min()} p25={np.percentile(extra_reads,25):.0f} "
      f"med={np.median(extra_reads):.0f} p75={np.percentile(extra_reads,75):.0f} max={extra_reads.max()}")

# 不同 min-reads 阈值下：保留的 TP/FP
print("\nmin-reads 阈值对 TP/FP 的影响：")
for t in [1, 2, 3, 5, 10, 20, 30, 50]:
    tp = int((true_reads >= t).sum()); fp = int((extra_reads >= t).sum())
    P = tp / (tp + fp) if tp + fp else 0
    R = tp / len(true_reads)
    F1 = 2*P*R/(P+R) if P+R else 0
    print(f"  min={t:3d} TP={tp:4d} FP={fp:4d} P={P:.3f} R={R:.3f} F1={F1:.3f}")
