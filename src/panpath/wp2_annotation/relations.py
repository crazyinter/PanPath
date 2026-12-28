"""多关系边构建：骨架邻接关系 + 路径共现 PPMI 关系。

共现关系基于家族在各基因组的存在矩阵（PAV）计算正点互信息，
每个节点取 top-k PPMI 邻居，刻画群体层面的协同出现（操纵子/共获得）。
重组与反向互补关系在数据层预留，后续接入更细坐标后启用。
"""
from __future__ import annotations

import numpy as np
import torch

from scipy.sparse import csr_matrix
from scipy.stats import hypergeom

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


def build_robust_cooccur(
    pav: torch.Tensor,
    top_k: int = 10,
    min_cooccur: int = 4,
    max_pvalue: float = 1e-4,
    min_jaccard: float = 0.5,
    max_freq_ratio: float = 0.9,
) -> tuple[torch.Tensor, torch.Tensor]:
    """对低频和高频都稳健的共现边，替代在开放泛基因组上失效的 PPMI。

    设计要点：
    1. 支持度门槛 co >= min_cooccur，排除偶然共现；
    2. 超几何富集检验 p <= max_pvalue 仅作"真实相关"的硬门槛，对稀有事件
       保守，不参与权重（避免小样本下 PPMI 对稀有事件的高估）；
    3. 排除出现频率 >= max_freq_ratio 的近核心基因，它们 PAV 无信息量，
       其普遍共现会让显著性在大样本下反向膨胀，这类基因只靠骨架边；
    4. 权重直接用 Jaccard 效应量，强耦合（操纵子/共获得元件）权重高。
    每个节点按 Jaccard 取 top-k。返回双向 (edge_index, 权重)。
    """
    X = csr_matrix(pav.numpy())
    n_genomes = X.shape[1]
    counts = np.asarray(X.sum(axis=1)).ravel()
    S = (X @ X.T).tocoo()

    # 满足支持度门槛的无向候选对
    mask = (S.row != S.col) & (S.data >= min_cooccur) & (S.row < S.col)
    a = S.row[mask]; b = S.col[mask]; c = S.data[mask].astype(float)
    ca = counts[a]; cb = counts[b]

    # 显著性门槛（向量化）
    pval = hypergeom.sf(c - 1, n_genomes, cb, ca)
    # 排除近核心基因 + 显著性门槛
    informative = (ca < max_freq_ratio * n_genomes) & \
        (cb < max_freq_ratio * n_genomes)
    keep = (pval <= max_pvalue) & informative
    a, b, c, ca, cb = a[keep], b[keep], c[keep], ca[keep], cb[keep]

    jaccard = c / (ca + cb - c)
    keep_j = jaccard >= min_jaccard
    a, b, jaccard = a[keep_j], b[keep_j], jaccard[keep_j]

    # 每个节点按 Jaccard 取 top-k（两个方向都登记）
    node = np.concatenate([a, b])
    other = np.concatenate([b, a])
    sc = np.concatenate([jaccard, jaccard])
    order = np.lexsort((-sc, node))
    node, other, sc = node[order], other[order], sc[order]
    boundaries = np.r_[0, np.flatnonzero(np.diff(node)) + 1, len(node)]
    keep_rows = np.zeros(len(node), dtype=bool)
    for start, end in zip(boundaries[:-1], boundaries[1:]):
        keep_rows[start:min(end, start + top_k)] = True
    node, other, sc = node[keep_rows], other[keep_rows], sc[keep_rows]

    # 写回双向边
    src = np.concatenate([node, other])
    dst = np.concatenate([other, node])
    weights = np.concatenate([sc, sc])
    edge_index = torch.from_numpy(np.vstack([src, dst])).long()
    w = torch.from_numpy(weights).float()
    return edge_index, w


def build_relation_edge_index_robust(
    skeleton_edge_index: torch.Tensor,
    pav: torch.Tensor,
    top_k: int = 10,
) -> tuple[torch.Tensor, torch.Tensor, int]:
    """骨架关系 + 稳健共现关系，输出格式与 build_relation_edge_index 一致。"""
    co_edges, co_w = build_robust_cooccur(pav, top_k=top_k)
    sk_rel = torch.full((skeleton_edge_index.shape[1],), REL_SKELETON,
                        dtype=torch.long)
    co_rel = torch.full((co_edges.shape[1],), REL_COOCCUR, dtype=torch.long)
    edge_index = torch.cat([skeleton_edge_index, co_edges], dim=1)
    rel_type = torch.cat([sk_rel, co_rel], dim=0)
    edge_rel_weight = torch.cat(
        [torch.ones(skeleton_edge_index.shape[1]), co_w], dim=0
    )
    return edge_index, rel_type, 2, edge_rel_weight
