"""对比 full / leave 节点证据，核验跨株锚定的节点一致性。"""
from pathlib import Path

import numpy as np

PROC = Path(__file__).resolve().parents[3] / "data/03_processed"
holdout = PROC / "holdout_GCF_051521945.1"
full = np.load(holdout / "node_evidence_full.npz")
leave = np.load(holdout / "node_evidence_leave.npz")

fr, lr = full["node_reads"], leave["node_reads"]
fn = set(np.where(fr > 0)[0]); ln = set(np.where(lr > 0)[0])
inter = fn & ln
union = fn | ln
print(f"full 节点 {len(fn)}，leave 节点 {len(ln)}")
print(f"节点交集 {len(inter)}，Jaccard {len(inter)/len(union):.4f}")
print(f"仅 full 有 {len(fn-ln)}，仅 leave 有 {len(ln-fn)}")

# 共有节点 reads 数相关性
x = fr[list(inter)]; y = lr[list(inter)]
corr = np.corrcoef(x, y)[0, 1]
print(f"共有节点 reads 数 Pearson 相关 {corr:.4f}")
print(f"reads 相对偏差中位 {np.median(np.abs(x-y)/np.maximum(x,1)):.4f}")
