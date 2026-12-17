"""自监督预训练：掩码节点建模、路径生成 next-gene、图对比学习。

三个任务共享 PanPathEncoder，损失加权求和，用于在无标签全量图上预训练，
缓解功能标签稀疏问题。
"""
from __future__ import annotations

import torch
from torch import nn
from torch.nn import functional as F


def corrupt_features(
    x: torch.Tensor, mask_ratio: float = 0.15
) -> tuple[torch.Tensor, torch.Tensor]:
    """随机节点特征掩码，返回掩码后的特征与掩码布尔向量。"""
    num = x.size(0)
    mask = torch.rand(num, device=x.device) < mask_ratio
    x_corr = x.clone()
    x_corr[mask] = 0.0
    return x_corr, mask


def drop_edges(
    edge_index: torch.Tensor,
    rel_type: torch.Tensor,
    edge_w: torch.Tensor,
    drop_ratio: float = 0.1,
) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
    """按无向对随机丢弃边（简化为按有向边独立丢弃）。"""
    keep = torch.rand(edge_index.shape[1], device=edge_index.device) >= drop_ratio
    return edge_index[:, keep], rel_type[keep], edge_w[keep]


class MaskedNodeModeling(nn.Module):
    """掩码节点并重建目标连续特征（默认 ESM 语义特征）。"""

    def __init__(self, hidden_dim: int, target_dim: int) -> None:
        super().__init__()
        self.decoder = nn.Sequential(
            nn.Linear(hidden_dim, hidden_dim),
            nn.GELU(),
            nn.Linear(hidden_dim, target_dim),
        )

    def forward(
        self, h: torch.Tensor, mask: torch.Tensor, target: torch.Tensor
    ) -> torch.Tensor:
        if mask.sum() == 0:
            return torch.tensor(0.0, device=h.device)
        pred = self.decoder(h[mask])
        return F.mse_loss(pred, target[mask])


class PathGeneration(nn.Module):
    """next-gene 预测：在单倍型路径上由当前节点预测下一节点。"""

    def __init__(self, hidden_dim: int, num_nodes: int) -> None:
        super().__init__()
        self.head = nn.Linear(hidden_dim, num_nodes)

    def forward(
        self, h: torch.Tensor, walks: dict, max_pairs: int = 4000
    ) -> torch.Tensor:
        prev, nxt = [], []
        for contig_paths in walks.values():
            for path in contig_paths:
                for a, b in zip(path[:-1], path[1:]):
                    prev.append(a)
                    nxt.append(b)
        if not prev:
            return torch.tensor(0.0, device=h.device)
        if len(prev) > max_pairs:
            sel = torch.randperm(len(prev))[:max_pairs]
            prev = [prev[i] for i in sel.tolist()]
            nxt = [nxt[i] for i in sel.tolist()]
        logits = self.head(h[torch.tensor(prev, device=h.device)])
        target = torch.tensor(nxt, device=h.device)
        return F.cross_entropy(logits, target)


class GraphContrastive(nn.Module):
    """节点级 InfoNCE：两个随机增强视图下同一节点互为正样本。"""

    def __init__(self, temperature: float = 0.2) -> None:
        super().__init__()
        self.temperature = temperature

    def loss_from_views(
        self, z1: torch.Tensor, z2: torch.Tensor
    ) -> torch.Tensor:
        z1 = F.normalize(z1, dim=1)
        z2 = F.normalize(z2, dim=1)
        logits = (z1 @ z2.t()) / self.temperature
        labels = torch.arange(z1.size(0), device=z1.device)
        return (
            F.cross_entropy(logits, labels)
            + F.cross_entropy(logits.t(), labels)
        ) / 2


class SSLTrainer(nn.Module):
    """封装三任务与权重，给定一批原始输入计算总损失。"""

    def __init__(
        self,
        encoder,
        target_dim: int,
        num_nodes: int,
        weights: tuple[float, float, float] = (1.0, 1.0, 0.5),
        temperature: float = 0.2,
    ) -> None:
        super().__init__()
        self.encoder = encoder
        self.w = weights
        self.mgm = MaskedNodeModeling(encoder.fusion.proj_esm.out_features, target_dim)
        self.path_gen = PathGeneration(
            encoder.fusion.proj_esm.out_features, num_nodes
        )
        self.contrast = GraphContrastive(temperature)

    def forward(
        self,
        esm_x,
        kmer_x,
        struct_x,
        edge_index,
        rel_type,
        edge_w,
        walks,
    ) -> dict[str, torch.Tensor]:
        # 视图1：掩码节点（MGM）
        esm_corr, node_mask = corrupt_features(esm_x)
        h1 = self.encoder(
            esm_corr, kmer_x, struct_x, edge_index, rel_type, edge_w, walks
        )
        loss_mgm = self.mgm(h1, node_mask, esm_x)

        # 路径生成用干净视图
        h_clean = self.encoder(
            esm_x, kmer_x, struct_x, edge_index, rel_type, edge_w, walks
        )
        loss_path = self.path_gen(h_clean, walks)

        # 视图2：边 dropout，对比 h1 与 h2
        e2, r2, w2 = drop_edges(edge_index, rel_type, edge_w)
        h2 = self.encoder(
            esm_x, kmer_x, struct_x, e2, r2, w2, walks
        )
        loss_con = self.contrast.loss_from_views(h_clean, h2)

        total = (
            self.w[0] * loss_mgm
            + self.w[1] * loss_path
            + self.w[2] * loss_con
        )
        return {
            "total": total,
            "mgm": loss_mgm,
            "path": loss_path,
            "contrast": loss_con,
        }
