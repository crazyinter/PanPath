"""统计清洗后获得性标签在节点级的规模与家族分布，为节点级 mask 补全实验做准备。"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
CLEAN = ROOT / "data/03_processed/clean_labels_308"

amr_n = np.load(CLEAN / "acquired_amr_node_labels.npy")
vf_n = np.load(CLEAN / "acquired_vf_node_labels.npy")
amr_names = json.load(open(CLEAN / "acquired_amr_families.json"))
vf_names = json.load(open(CLEAN / "acquired_vf_names.json"))

amr_member = (amr_n == 1).any(axis=1)
vf_member = (vf_n == 1).any(axis=1)
print(f"节点总数 {amr_n.shape[0]}")
print(f"获得性 AMR 家族成员节点 {int(amr_member.sum())}")
print(f"附属 VF 成员节点 {int(vf_member.sum())}")
print(f"两者并集 {int((amr_member | vf_member).sum())}")

# 每节点带几个标签（检查是否多标签）
alln = np.hstack([amr_n, vf_n])
nlab = (alln == 1).sum(axis=1)
print("带标签节点的标签数分布：",
      {int(k): int((nlab == k).sum()) for k in sorted(set(nlab)) if k > 0})

# 每家族成员节点数（取成员数 >=5 的家族，保证可划分）
print("\n=== AMR 家族成员节点数（>=3）===")
for j, nm in enumerate(amr_names):
    c = int((amr_n[:, j] == 1).sum())
    if c >= 3:
        print(f"  {nm[:45]:45s} {c}")
print(f"\n=== VF 家族成员节点数分布 ===")
counts = sorted([int((vf_n[:, j] == 1).sum()) for j in range(vf_n.shape[1])],
                reverse=True)
print(f"成员节点数 top20: {counts[:20]}")
print(f"成员>=5 的 VF 家族数：{sum(1 for c in counts if c >= 5)}")
print(f"成员>=3 的 VF 家族数：{sum(1 for c in counts if c >= 3)}")
