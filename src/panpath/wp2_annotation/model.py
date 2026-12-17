"""PanPath 统一编码器：融合多模态特征，经关系图注意力与超图 Transformer 得到节点表示。

输出的节点隐表示供自监督预训练与多标签功能头共享，是整个 WP2 的主干。
"""
from __future__ import annotations

import torch
from torch import nn

from panpath.features import GatedFusion
from panpath.wp2_annotation import HypergraphTransformer, RPGATConv
from panpath.wp2_annotation import build_hyperedges


class PanPathEncoder(nn.Module):
    """门控融合 → 多层 R-PGAT → 超图 Transformer。"""

    def __init__(
        self,
        esm_dim: int = 1280,
        kmer_dim: int = 512,
        struct_dim: int = 7,
        hidden_dim: int = 256,
        num_relations: int = 2,
        gnn_layers: int = 3,
        heads: int = 4,
        dropout: float = 0.2,
        use_hypergraph: bool = True,
        hyper_window: int = 30,
        hyper_stride: int = 15,
    ) -> None:
        super().__init__()
        self.use_hypergraph = use_hypergraph
        self.hyper_window = hyper_window
        self.hyper_stride = hyper_stride

        self.fusion = GatedFusion(
            esm_dim, kmer_dim, struct_dim, hidden_dim
        )
        self.input_drop = nn.Dropout(dropout)

        self.gnn_layers = nn.ModuleList()
        self.norms = nn.ModuleList()
        for _ in range(gnn_layers):
            self.gnn_layers.append(
                RPGATConv(
                    hidden_dim,
                    hidden_dim // heads,
                    num_relations,
                    heads=heads,
                    dropout=dropout,
                )
            )
            self.norms.append(nn.LayerNorm(hidden_dim))

        if use_hypergraph:
            self.hypergraph = HypergraphTransformer(
                hidden_dim, heads=heads, dropout=dropout
            )

    def forward(
        self,
        esm_x: torch.Tensor,
        kmer_x: torch.Tensor,
        struct_x: torch.Tensor,
        edge_index: torch.Tensor,
        rel_type: torch.Tensor,
        edge_w: torch.Tensor,
        walks: dict | None = None,
    ) -> torch.Tensor:
        h = self.fusion(esm_x, kmer_x, struct_x)
        h = self.input_drop(h)
        for conv, norm in zip(self.gnn_layers, self.norms):
            update = conv(h, edge_index, rel_type, edge_w)
            h = norm(h + update)

        if self.use_hypergraph and walks is not None:
            incidence = build_hyperedges(
                walks, self.hyper_window, self.hyper_stride
            ).to(h.device)
            h = self.hypergraph(h, incidence)
        return h
