"""多模态门控融合：把 ESM 语义、k-mer 组成、结构统计三路特征投影并门控加权。

门控权重由节点自身的三路原始特征决定，对三个流做 softmax 加权，
让模型在不同类型基因上自适应选择信息来源。
"""
from __future__ import annotations

import torch
from torch import nn


class GatedFusion(nn.Module):
    """三流连结式门控融合。"""

    def __init__(
        self,
        esm_dim: int,
        kmer_dim: int,
        struct_dim: int,
        hidden_dim: int,
    ) -> None:
        super().__init__()
        self.proj_esm = nn.Linear(esm_dim, hidden_dim)
        self.proj_kmer = nn.Linear(kmer_dim, hidden_dim)
        self.proj_struct = nn.Linear(struct_dim, hidden_dim)
        self.gate = nn.Linear(esm_dim + kmer_dim + struct_dim, 3)

    def forward(
        self,
        esm_x: torch.Tensor,
        kmer_x: torch.Tensor,
        struct_x: torch.Tensor,
    ) -> torch.Tensor:
        h_esm = self.proj_esm(esm_x)
        h_kmer = self.proj_kmer(kmer_x)
        h_struct = self.proj_struct(struct_x)

        gate_logits = self.gate(torch.cat([esm_x, kmer_x, struct_x], dim=1))
        gates = torch.softmax(gate_logits, dim=1).unsqueeze(-1)

        stacked = torch.stack([h_esm, h_kmer, h_struct], dim=1)
        return (stacked * gates).sum(dim=1)
