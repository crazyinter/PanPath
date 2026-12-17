"""数据划分：分层随机划分与 MMseqs2 同源严格划分。

科学评估必须防止同源泄漏。第一版提供按主标签分层的随机划分；
MMseqs2 划分依据蛋白序列聚类，把同源家族整体放进同一集合，
模拟对未见同源基因的归纳泛化。
"""
from __future__ import annotations

import numpy as np
import torch


def annotated_mask(labels: torch.Tensor) -> np.ndarray:
    """返回已标注节点（整行标签有效）的布尔掩码。"""
    return (labels >= 0).all(dim=1).cpu().numpy()


def stratified_split(
    labels: torch.Tensor,
    ratios: tuple[float, float, float] = (0.7, 0.15, 0.15),
    seed: int = 42,
) -> dict[str, np.ndarray]:
    """按节点主标签分组，组内按比例切分 train/val/test。"""
    mask = annotated_mask(labels)
    idx = np.where(mask)[0]
    y = labels.cpu().numpy()[idx]
    primary = y.argmax(axis=1)

    rng = np.random.default_rng(seed)
    buckets: dict[int, list[int]] = {}
    for local_i, group in enumerate(primary):
        buckets.setdefault(group, []).append(idx[local_i])

    splits = {"train": [], "val": [], "test": []}
    for members in buckets.values():
        rng.shuffle(members)
        n = len(members)
        n_train = int(round(n * ratios[0]))
        n_val = int(round(n * ratios[1]))
        splits["train"].extend(members[:n_train])
        splits["val"].extend(members[n_train : n_train + n_val])
        splits["test"].extend(members[n_train + n_val :])

    return {k: np.asarray(v) for k, v in splits.items()}


def mmseqs_split(
    cluster_tsv: str,
    labels: torch.Tensor,
    ratios: tuple[float, float, float] = (0.7, 0.15, 0.15),
    seed: int = 42,
) -> dict[str, np.ndarray]:
    """读取 MMseqs2 cluster TSV（代表成员\t成员），按聚类整体划分。

    只有已标注节点参与；含已标注节点的聚类整体分配，保证同源不跨集合。
    """
    mask = annotated_mask(labels)
    valid_global = set(np.where(mask)[0].tolist())

    # 成员蛋白 id -> 节点索引的映射由调用方保证 cluster 使用节点序，
    # 这里约定 TSV 第二列是节点整数索引。
    clusters: dict[str, list[int]] = {}
    with open(cluster_tsv, encoding="utf-8") as fh:
        for line in fh:
            rep, member = line.rstrip("\n").split("\t")[:2]
            node = int(member)
            if node in valid_global:
                clusters.setdefault(rep, []).append(node)

    rng = np.random.default_rng(seed)
    rep_ids = list(clusters.keys())
    rng.shuffle(rep_ids)
    total = sum(len(clusters[r]) for r in rep_ids)
    n_train = ratios[0] * total
    n_val = ratios[1] * total

    out = {"train": [], "val": [], "test": []}
    cur = 0
    for r in rep_ids:
        members = clusters[r]
        if cur < n_train:
            target = "train"
        elif cur < n_train + n_val:
            target = "val"
        else:
            target = "test"
        out[target].extend(members)
        cur += len(members)
    return {k: np.asarray(v) for k, v in out.items()}
