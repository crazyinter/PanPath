"""诊断 308 大图 PPMI 共现边质量：稀有基因贡献、共现计数与权重分布。"""
from __future__ import annotations

import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

import numpy as np
import torch

PROC = PROJECT_ROOT / "data/03_processed"
data = torch.load(PROC / "pangenome_pyg_308.pt", weights_only=False)
X = data.pav.float().numpy()
n_genomes = X.shape[1]
counts = X.sum(axis=1)
co = X @ X.T

with np.errstate(divide="ignore", invalid="ignore"):
    log_p = np.log(counts / n_genomes)
    pmi = np.log(co / n_genomes) - log_p[:, None] - log_p
ppmi = np.maximum(pmi, 0)
ppmi[co < 2] = 0
np.fill_diagonal(ppmi, 0)

# 复现 top-k 选边（k=10），记录每条无向边的中间量
edges = []
for i in range(ppmi.shape[0]):
    nz = np.flatnonzero(ppmi[i])
    if nz.size == 0:
        continue
    if nz.size > 10:
        nz = nz[np.argsort(ppmi[i][nz])[-10:]]
    for j in nz:
        if i < j:
            edges.append((i, j, co[i, j], ppmi[i, j]))

e_co = np.array([e[2] for e in edges])
e_w = np.array([e[3] for e in edges])
ci = np.array([counts[e[0]] for e in edges])
cj = np.array([counts[e[1]] for e in edges])
minc = np.minimum(ci, cj)

print(f"无向 PPMI 边数（top10 后）：{len(edges)}")
print(f"共现计数 co 分布：min {e_co.min():.0f} / 中位 {np.median(e_co):.0f} "
      f"/ max {e_co.max():.0f}")
for t in (2, 3, 5, 10):
    print(f"  co == {t:2d} 的边：{(e_co == t).sum()}（{np.mean(e_co == t):.1%}）")
print(f"PPMI 权重分布：min {e_w.min():.3f} / 中位 {np.median(e_w):.3f} "
f"/ max {e_w.max():.3f}")
print("端点中较少出现者的基因组数 min(counts_i,counts_j) 分布：")
for t in (2, 3, 5, 10, 20):
    print(f"  mincounts <= {t:2d}：{(minc <= t).sum()}（{np.mean(minc <= t):.1%}）")

# 高权重边是否主要来自稀有基因
hi = e_w >= np.percentile(e_w, 90)
print(f"\n权重前 10% 的边（{hi.sum()} 条）中，mincounts<=5 的比例："
      f"{np.mean(minc[hi] <= 5):.1%}")
print("示例高权重边（前 10）：")
order = np.argsort(e_w)[::-1][:10]
for k in order:
    i, j, c, w = edges[k]
    print(f"  node{i}-node{j} co={c:.0f} counts=({counts[i]:.0f},"
          f"{counts[j]:.0f}) ppmi={w:.3f}")

# 节点出现频率总览
print("\n节点 counts 分布：")
for t in (1, 2, 3, 5, 10):
    print(f"  counts <= {t:2d}：{(counts <= t).sum()}")
