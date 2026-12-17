"""节点结构统计特征：度、长度、家族规模、覆盖度与分区 one-hot。

连续偏态变量先 log1p 再 z-score，分区用 one-hot，输出可直接送入模型的稠密矩阵。
"""
from __future__ import annotations

import torch


def _zscore(x: torch.Tensor) -> torch.Tensor:
    std = x.std()
    if std > 0:
        return (x - x.mean()) / std
    return x - x.mean()


def structural_features(data) -> torch.Tensor:
    """从 PyG Data 计算结构特征矩阵。

    需要字段 edge_index、gene_length、nb_genes、pav、partition_id。
    """
    num_nodes = data.num_nodes

    # 无向图按双向写入，度需除以 2 还原真实邻接数
    deg = torch.zeros(num_nodes, dtype=torch.float32)
    idx = data.edge_index[0]
    ones = torch.ones(idx.shape[0], dtype=torch.float32)
    deg.index_add_(0, idx, ones)
    deg = deg / 2.0

    length = data.gene_length.float()
    nb_genes = data.nb_genes.float()
    coverage = data.pav.mean(dim=1).float()

    numeric = torch.stack(
        [
            _zscore(torch.log1p(deg)),
            _zscore(torch.log1p(length)),
            _zscore(torch.log1p(nb_genes)),
            _zscore(coverage),
        ],
        dim=1,
    )

    # 分区 one-hot（persistent/shell/cloud），未知分区全 0
    partition_onehot = torch.zeros((num_nodes, 3), dtype=torch.float32)
    valid = data.partition_id >= 0
    partition_onehot[valid, data.partition_id[valid]] = 1.0

    return torch.cat([numeric, partition_onehot], dim=1)
