"""单倍型超图：把路径上的基因集合组织为超边，建模高阶共现。

超边由单倍型路径的滑动窗口生成（对应操纵子/基因簇尺度），
节点与超边双向聚合得到超边感知表示，再在超边表示上做 Transformer
自注意力，刻画不同功能模块之间的长程关系。
"""
from __future__ import annotations

import torch
from torch import nn


def build_hyperedges(
    walks: dict[str, list[list[int]]],
    window: int = 30,
    stride: int = 15,
) -> torch.Tensor:
    """从单倍型路径用滑动窗口构建超边。

    返回 E_hyper x max_size 的节点索引矩阵，不足处用 -1 填充。
    """
    edges: list[list[int]] = []
    for contig_paths in walks.values():
        for path in contig_paths:
            if len(path) <= window:
                edges.append(path)
                continue
            for start in range(0, len(path) - window + 1, stride):
                edges.append(path[start : start + window])
            # 覆盖尾部残余窗口
            if (len(path) - window) % stride != 0:
                edges.append(path[-window:])

    max_size = max(len(e) for e in edges)
    incidence = torch.full((len(edges), max_size), -1, dtype=torch.long)
    for i, edge in enumerate(edges):
        incidence[i, : len(edge)] = torch.tensor(edge, dtype=torch.long)
    return incidence


def _node_to_edge(
    x: torch.Tensor, incidence: torch.Tensor
) -> torch.Tensor:
    """聚合节点表示到超边，填充位忽略。"""
    E, K = incidence.shape
    mask = incidence >= 0
    valid_nodes = incidence.clamp(min=0)
    gathered = x[valid_nodes]
    gathered = gathered * mask.unsqueeze(-1).float()
    denom = mask.sum(1).clamp(min=1).unsqueeze(-1).float()
    return gathered.sum(1) / denom


def _edge_to_node(
    node_num: int,
    edge_repr: torch.Tensor,
    incidence: torch.Tensor,
) -> torch.Tensor:
    """聚合关联超边表示回节点。"""
    E, K = incidence.shape
    mask = incidence >= 0
    out = torch.zeros(
        node_num, edge_repr.size(1), dtype=edge_repr.dtype,
        device=edge_repr.device,
    )
    deg = torch.zeros(
        node_num, 1, dtype=edge_repr.dtype, device=edge_repr.device
    )
    flat_nodes = incidence[mask]
    flat_repr = edge_repr.unsqueeze(1).expand(-1, K, -1)[mask]
    out.index_add_(0, flat_nodes, flat_repr)
    deg.index_add_(
        0,
        flat_nodes,
        torch.ones(flat_nodes.size(0), 1, device=edge_repr.device),
    )
    return out / deg.clamp(min=1)


class HypergraphTransformer(nn.Module):
    """超图卷积 + 超边 Transformer 的编码模块。"""

    def __init__(
        self,
        hidden_dim: int,
        num_transformer_layers: int = 1,
        heads: int = 4,
        dropout: float = 0.2,
    ) -> None:
        super().__init__()
        self.node_in = nn.Linear(hidden_dim, hidden_dim)
        self.edge_in = nn.Linear(hidden_dim, hidden_dim)
        encoder_layer = nn.TransformerEncoderLayer(
            d_model=hidden_dim,
            nhead=heads,
            dim_feedforward=hidden_dim * 2,
            dropout=dropout,
            batch_first=True,
        )
        self.transformer = nn.TransformerEncoder(
            encoder_layer, num_layers=num_transformer_layers
        )
        self.node_out = nn.Linear(hidden_dim, hidden_dim)
        self.norm = nn.LayerNorm(hidden_dim)

    def forward(
        self, x: torch.Tensor, incidence: torch.Tensor
    ) -> torch.Tensor:
        h = self.node_in(x)
        edge_repr = _node_to_edge(h, incidence)
        edge_repr = self.edge_in(edge_repr)
        edge_repr = self.transformer(edge_repr)
        node_update = _edge_to_node(x.size(0), edge_repr, incidence)
        return self.norm(x + self.node_out(node_update))
