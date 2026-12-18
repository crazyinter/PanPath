#!/usr/bin/env python3
import json
from pathlib import Path

import numpy as np

G = Path("/mnt/g/DoubaoData/chats/2026-12-17/PanPath")
nl = np.load(G / "data/03_processed/clean_labels_308/acquired_amr_node_labels.npy")
print("node label shape:", nl.shape, "dtype:", nl.dtype)
print("positive entries:", int((nl > 0).sum()), "labeled nodes:", int((nl.sum(1) > 0).sum()))

# 看一个有标签节点对应哪些家族
fams = json.load(open(G / "data/03_processed/clean_labels_308/acquired_amr_families.json"))
idx = np.where(nl.sum(1) > 0)[0][:5]
for i in idx:
    print(f"node {i}:", [fams[j] for j in np.where(nl[i] > 0)[0]])

# anchor_mapping 里 locus 命名是否含基因名
import gzip
with gzip.open(G / "data/03_processed/anchor_308/anchor_mapping.csv.gz", "rt") as fh:
    for k, line in enumerate(fh):
        if k <= 2:
            print(line.strip())
        else:
            break
