#!/usr/bin/env python3
"""分析高深度额外节点 vs 共有节点的证据特征，寻找干净的证据归一化门槛。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

from pathlib import Path
import numpy as np

P = _ROOT
prev = np.load(P / "data/03_processed/anchor_308/node_prevalence.npz")
mock = np.load(P / "data/04_external/mock_evidence/ecoli_1.npz")
real = np.load(P / "data/04_external/full_evidence/562.100023.npz")
m_set = set(np.where(mock["g_reads"] > 0)[0])
r_set = set(np.where(real["g_reads"] > 0)[0])
extra = sorted(m_set - r_set)
common = sorted(m_set & r_set)
print(f"额外节点{len(extra)} 共有节点{len(common)}")

for name, nodes in [("额外", extra), ("共有", common)]:
    reads = mock["g_reads"][nodes]; ident = mock["g_ident"][nodes]
    pv = prev["prevalence"][nodes]
    print(f"\n{name}节点: reads中位={np.median(reads):.0f} reads最大={reads.max()} "
          f"ident中位={np.median(ident):.3f} prevalence中位={np.median(pv):.4f}")
    print(f"  reads分布: 1-2条占比={np.mean(reads<=2):.3f} <=5占比={np.mean(reads<=5):.3f}")

# 测试 reads 门槛
for thr in [2, 3, 5, 8, 10]:
    kept_extra = sum(mock["g_reads"][i] >= thr for i in extra)
    kept_common = sum(mock["g_reads"][i] >= thr for i in common)
    print(f"reads>={thr}: 保留额外{kept_extra}/{len(extra)} 共有保留{kept_common}/{len(common)}")
