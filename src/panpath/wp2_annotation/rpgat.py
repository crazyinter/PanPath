"""R-PGAT：关系型路径感知图注意力层。

共享节点变换，关系特定注意力参数，并把关系嵌入与 PPMI 边权重纳入注意力，
在多关系边上做多头消息传递。基于 PyG MessagePassing 实现。
"""
from __future__ import annotations

import torch
from torch import nn
from torch.nn import functional as F
from torch_geometric.nn import MessagePassing
from torch_geometric.utils import softmax


class RPGATConv(MessagePassing):
    """单层多关系多头图注意力卷积。"""

    def __init__(
        self,
        in_dim: int,
        out_dim: int,
        num_relations: int,
        heads: int = 4,
        dropout: float = 0.2,
    ) -> None:
        super().__init__(aggr="add", node_dim=0)
        self.heads = heads
        self.out_dim = out_dim
        self.num_relations = num_relations
        self.dropout = dropout

        self.lin = nn.Linear(in_dim, heads * out_dim, bias=False)
        # 关系特定的源/目标注意力向量
        self.att_src = nn.Parameter(
            torch.empty(num_relations, heads, out_dim)
        )
        self.att_dst = nn.Parameter(
            torch.empty(num_relations, heads, out_dim)
        )
        self.rel_emb = nn.Parameter(
            torch.empty(num_relations, heads, out_dim)
        )
        self.bias = nn.Parameter(torch.zeros(heads * out_dim))
        self._reset_parameters()

    def _reset_parameters(self) -> None:
        nn.init.xavier_uniform_(self.lin.weight)
        nn.init.xavier_uniform_(self.att_src)
        nn.init.xavier_uniform_(self.att_dst)
        nn.init.xavier_uniform_(self.rel_emb)
        nn.init.zeros_(self.bias)

    def forward(
        self,
        x: torch.Tensor,
        edge_index: torch.Tensor,
        edge_type: torch.Tensor,
        edge_weight: torch.Tensor | None = None,
    ) -> torch.Tensor:
        H, D = self.heads, self.out_dim
        x_proj = self.lin(x).view(-1, H, D)

        # 预计算每个关系下节点的注意力分量
        # alpha_src[i, r] = x_i · a_r
        alpha_src = torch.einsum(
            "nhd,rhd->nrh", x_proj, self.att_src
        )
        alpha_dst = torch.einsum(
            "nhd,rhd->nrh", x_proj, self.att_dst
        )

        out = self.propagate(
            edge_index,
            x_proj=x_proj,
            edge_type=edge_type,
            edge_weight=edge_weight,
            alpha_src=alpha_src,
            alpha_dst=alpha_dst,
            size=(x.size(0), x.size(0)),
        )
        out = out.reshape(-1, H * D) + self.bias
        return out

    def message(
        self,
        index,
        x_proj_j,
        edge_type,
        edge_weight,
        alpha_src,
        alpha_dst,
    ) -> torch.Tensor:
        alpha = self._edge_attention(
            index, x_proj_j, edge_type, edge_weight, alpha_src, alpha_dst
        )
        alpha = softmax(alpha, index, num_nodes=x_proj_j.size(0))
        alpha = F.dropout(alpha, p=self.dropout, training=self.training)

        msg = x_proj_j + self.rel_emb[edge_type]
        return msg * alpha.unsqueeze(-1)

    def _edge_attention(
        self,
        index,
        x_proj_j,
        edge_type,
        edge_weight,
        alpha_src,
        alpha_dst,
    ) -> torch.Tensor:
        # 通过 propagate 传入的索引在 message 中可用：
        # 目标节点索引由框架的 index 给出，邻居节点用 edge_index 第二行
        target = self._target_idx
        source = self._source_idx
        r = edge_type
        a_i = alpha_src[target, r]
        a_j = alpha_dst[source, r]
        alpha = F.leaky_relu(a_i + a_j, negative_slope=0.2)
        if edge_weight is not None:
            # PPMI 边权重作为加性偏置，骨架边权重为 1
            alpha = alpha + edge_weight.unsqueeze(-1)
        return alpha

    def propagate(self, edge_index, **kwargs):  # type: ignore[override]
        # 缓存边端点，供注意力计算按关系索引
        self._target_idx = edge_index[1]
        self._source_idx = edge_index[0]
        return super().propagate(edge_index, **kwargs)
