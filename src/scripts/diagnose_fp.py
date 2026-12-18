#!/usr/bin/env python3
"""诊断FP节点与纯背景命中集合、背景基因组锚定的关系。"""
from pathlib import Path
import numpy as np

EV = Path("/mnt/g/DoubaoData/chats/2026-12-17/PanPath/data/04_external/mock_evidence")
pure = np.load(EV / "ecoli_1.npz")
g_true = set(np.where(pure["g_reads"] > 0)[0])
bg0 = set(np.where(np.load(EV / "ecoli_0.npz")["g_reads"] > 0)[0])

for tag in ["ecoli_0.5", "ecoli_0.1", "ecoli_0.01", "ecoli_0.001"]:
    hit = set(np.where(np.load(EV / f"{tag}.npz")["g_reads"] > 0)[0])
    fp = hit - g_true
    print(f"{tag}: FP={len(fp)} 其中落在ecoli_0集合内={len(fp & bg0)} "
          f"无法被ecoli_0解释={len(fp - bg0)}")
print(f"\necoli_0命中={len(bg0)}，其中与真节点重叠(共享核心)={len(bg0 & g_true)}，"
      f"纯背景特有={len(bg0 - g_true)}")
