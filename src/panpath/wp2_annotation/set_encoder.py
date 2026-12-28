"""集合级编码器：成员节点表示 → 集合内自注意力 → PMA 池化 → 集合向量。

成员节点表示由 PanPathEncoder 共享提供；集合内成员做多头自注意力，
再用可学习 seed 的 PMA 把变长集合聚合为单一向量，供集合级多标签分类。
支持 padding 与 key_padding_mask 批量处理。
"""
from __future__ import annotations

import torch
from torch import nn


class SetEncoder(nn.Module):
    """变长基因集合的 Set Transformer 编码器。"""

    def __init__(
        self,
        hidden_dim: int = 256,
        heads: int = 4,
        num_transformer_layers: int = 2,
        dropout: float = 0.2,
        mean_pool: bool = False,
    ) -> None:
        super().__init__()
        self.mean_pool = mean_pool
        self.member_in = nn.Linear(hidden_dim, hidden_dim)
        layer = nn.TransformerEncoderLayer(
            d_model=hidden_dim, nhead=heads,
            dim_feedforward=hidden_dim * 2,
            dropout=dropout, batch_first=True,
        )
        self.transformer = nn.TransformerEncoder(
            layer, num_layers=num_transformer_layers
        )
        # PMA：可学习的单个查询 seed
        self.seed = nn.Parameter(torch.randn(1, 1, hidden_dim))
        self.pma = nn.MultiheadAttention(
            hidden_dim, heads, dropout=dropout, batch_first=True
        )
        self.norm = nn.LayerNorm(hidden_dim)

    def forward(
        self,
        node_h: torch.Tensor,
        member_batch: torch.Tensor,
        padding_mask: torch.Tensor,
    ) -> torch.Tensor:
        """member_batch: B x K 节点索引（填充位任意）；padding_mask: B x K，True 为填充。"""
        members = self.member_in(node_h[member_batch])
        if self.mean_pool:
            valid = (~padding_mask).unsqueeze(-1).float()
            pooled = (members * valid).sum(1) / valid.sum(1).clamp(min=1)
            return self.norm(pooled)
        members = self.transformer(members, src_key_padding_mask=padding_mask)

        B = member_batch.size(0)
        query = self.seed.expand(B, -1, -1)
        pooled, _ = self.pma(
            query, members, members, key_padding_mask=padding_mask
        )
        return self.norm(pooled.squeeze(1))


def collate_sets(samples: list[dict], device: str):
    """把集合样本整理为 padded 成员索引与 padding mask。"""
    max_k = max(len(s["members"]) for s in samples)
    B = len(samples)
    member_batch = torch.zeros(B, max_k, dtype=torch.long)
    padding_mask = torch.ones(B, max_k, dtype=torch.bool)
    for i, s in enumerate(samples):
        k = len(s["members"])
        member_batch[i, :k] = torch.tensor(s["members"], dtype=torch.long)
        padding_mask[i, :k] = False
    return member_batch.to(device), padding_mask.to(device)
