"""证据加权集合编码器（路径 B 核心）：锚定节点表示 + 锚定证据 → 样本向量。

在 Set Transformer + PMA 基础上，为每个锚定节点注入锚定证据（reads 支持、
分区、基因组频率），使模型能下调核心持家/弱支持节点、上调低频获得性基因，
抑制 reads 锚定的噪声节点。支持 anchor dropout（由训练脚本构造掩码）。
"""
from __future__ import annotations

import torch
from torch import nn


class EvidenceSetEncoder(nn.Module):
    def __init__(
        self,
        hidden_dim: int = 256,
        evidence_dim: int = 5,
        heads: int = 4,
        num_transformer_layers: int = 2,
        dropout: float = 0.2,
        mean_pool: bool = False,
        use_evidence: bool = True,
    ) -> None:
        super().__init__()
        self.mean_pool = mean_pool
        self.use_evidence = use_evidence
        self.member_in = nn.Linear(hidden_dim, hidden_dim)
        if use_evidence:
            self.evidence_in = nn.Sequential(
                nn.Linear(evidence_dim, hidden_dim), nn.GELU(),
                nn.Linear(hidden_dim, hidden_dim))
            self.combine = nn.Sequential(
                nn.Linear(hidden_dim * 2, hidden_dim), nn.GELU())
        layer = nn.TransformerEncoderLayer(
            d_model=hidden_dim, nhead=heads,
            dim_feedforward=hidden_dim * 2, dropout=dropout, batch_first=True)
        self.transformer = nn.TransformerEncoder(
            layer, num_layers=num_transformer_layers)
        self.seed = nn.Parameter(torch.randn(1, 1, hidden_dim))
        self.pma = nn.MultiheadAttention(
            hidden_dim, heads, dropout=dropout, batch_first=True)
        self.norm = nn.LayerNorm(hidden_dim)

    def forward(
        self,
        node_h: torch.Tensor,
        member_batch: torch.Tensor,
        padding_mask: torch.Tensor,
        evidence_batch: torch.Tensor | None = None,
    ) -> torch.Tensor:
        members = self.member_in(node_h[member_batch])
        if self.use_evidence and evidence_batch is not None:
            ev = self.evidence_in(evidence_batch)
            members = self.combine(torch.cat([members, ev], dim=-1))
        if self.mean_pool:
            valid = (~padding_mask).unsqueeze(-1).float()
            pooled = (members * valid).sum(1) / valid.sum(1).clamp(min=1)
            return self.norm(pooled)
        members = self.transformer(members, src_key_padding_mask=padding_mask)
        B = member_batch.size(0)
        query = self.seed.expand(B, -1, -1)
        pooled, _ = self.pma(
            query, members, members, key_padding_mask=padding_mask)
        return self.norm(pooled.squeeze(1))


def build_evidence_vector(
    node: int,
    reads: float,
    partition: int,
    freq: float,
) -> list:
    """构造 5 维证据：log reads、partition one-hot、genome frequency。"""
    import math
    onehot = [0.0, 0.0, 0.0]
    onehot[partition] = 1.0
    return [math.log1p(reads), *onehot, freq]


def collate_evidence_sets(samples: list[dict], device: str, num_partitions: int = 3):
    """整理成员索引、padding 与证据张量。样本含 members、evidence（等长 list）。"""
    max_k = max(len(s["members"]) for s in samples)
    B = len(samples)
    edim = len(samples[0]["evidence"][0])
    member_batch = torch.zeros(B, max_k, dtype=torch.long)
    padding_mask = torch.ones(B, max_k, dtype=torch.bool)
    evidence = torch.zeros(B, max_k, edim, dtype=torch.float)
    for i, s in enumerate(samples):
        k = len(s["members"])
        member_batch[i, :k] = torch.tensor(s["members"], dtype=torch.long)
        padding_mask[i, :k] = False
        evidence[i, :k] = torch.tensor(s["evidence"], dtype=torch.float)
    return (member_batch.to(device), padding_mask.to(device),
            evidence.to(device))
