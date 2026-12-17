"""多关系边构建：骨架邻接关系 + 路径共现 PPMI 关系。

共现关系基于家族在各基因组的存在矩阵（PAV）计算正点互信息，
每个节点取 top-k PPMI 邻居，刻画群体层面的协同出现（操纵子/共获得）。
重组与反向互补关系在数据层预留，后续接入更细坐标后启用。
"""
from __future__ import annotations

import numpy as np
import torch

# 关系类型 id
REL_SKELETON = 0
REL_COOCCUR = 1
REL_RECOMBINATION = 2
REL_REVCOMP = 3

RELATION_NAMES = {
    REL_SKELETON: "skeleton",
    REL_COOCCUR: "cooccurrence",
    REL_RECOMBINATION: "recombination",
    REL_REVCOMP: "revcomp",
}


def build_ppmi_edges(
    pav: torch.Tensor, top_k: int = 10, min_cooccur: int = 2
) -> tuple[torch.Tensor, torch.Tensor]:
    """从 PAV 构建共现 PPMI 边。

    返回 (edge_index 2 x E, ppmi 权重)，无向按双向写入。
    """
    X = pav.float().numpy()
    n_genomes = X.shape[1]
    counts = X.sum(axis=1)  # 各家族出现的基因组数
    co = X @ X.T  # 共现基因组数

    with np.errstate(divide="ignore", invalid="ignore"):
        # log p(i,j) - log p(i) - log p(j)
        log_pi = np.log(counts / n_genomes)
        log_pj = log_pi[:, None]
        log_pij = np.log(co / n_genomes)
        pmi = log_pij - log_pi[:, None] - log_pj
    ppmi = np.maximum(pmi, 0.0)
    # 屏蔽共现不足、自环
    ppmi[co < min_cooccur] = 0.0
    np.fill_diagonal(ppmi, 0.0)

    # 每个节点取 top-k（不足则取全部非零）
    src, dst, w = [], [], []
    for i in range(ppmi.shape[0]):
        row = ppmi[i]
        nz = np.flatnonzero(row)
        if nz.size == 0:
            continue
        if nz.size > top_k:
            nz = nz[np.argsort(row[nz])[-top_k:]]
        for j in nz:
            src.extend([i, j])
            dst.extend([j, i])
            w.extend([row[j], row[j]])

    edge_index = torch.tensor([src, dst], dtype=torch.long)
    weights = torch.tensor(w, dtype=torch.float32)
    return edge_index, weights


def build_relation_edge_index(
    skeleton_edge_index: torch.Tensor,
    pav: torch.Tensor,
    top_k: int = 10,
) -> tuple[torch.Tensor, torch.Tensor, int]:
    """整合两类关系，返回带关系类型的边、关系 id 向量与关系数。

    输出 edge_index 为合并后的 2 x E，rel_type 标记每条边的关系。
    """
    co_edges, co_w = build_ppmi_edges(pav, top_k=top_k)

    # 骨架关系（双向）
    sk_edges = skeleton_edge_index
    sk_rel = torch.full((sk_edges.shape[1],), REL_SKELETON, dtype=torch.long)
    co_rel = torch.full((co_edges.shape[1],), REL_COOCCUR, dtype=torch.long)

    edge_index = torch.cat([sk_edges, co_edges], dim=1)
    rel_type = torch.cat([sk_rel, co_rel], dim=0)
    edge_rel_weight = torch.cat(
        [torch.ones(sk_edges.shape[1]), co_w], dim=0
    )
    num_relations = 2
    return edge_index, rel_type, num_relations, edge_rel_weight
