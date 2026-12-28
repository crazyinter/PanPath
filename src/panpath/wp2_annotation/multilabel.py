"""多标签功能微调头：focal loss + 本体 DAG 层次约束。

功能标签高度稀疏且存在本体父子关系（如 GO、EC、抗性层级）。
focal loss 缓解正负样本不平衡，DAG 约束保证父类预测概率不低于子类。
"""
from __future__ import annotations

import torch
from torch import nn
from torch.nn import functional as F


class MultiLabelHead(nn.Module):
    """节点隐表示到多标签 logits。"""

    def __init__(
        self,
        hidden_dim: int,
        num_labels: int,
        dropout: float = 0.2,
    ) -> None:
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(hidden_dim, hidden_dim),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim, num_labels),
        )

    def forward(self, h: torch.Tensor) -> torch.Tensor:
        return self.net(h)


class FocalLoss(nn.Module):
    """多标签二分类 focal loss，忽略标签为 -1 的未标注位置。"""

    def __init__(self, gamma: float = 2.0, alpha: float | None = None) -> None:
        super().__init__()
        self.gamma = gamma
        self.alpha = alpha

    def forward(
        self, logits: torch.Tensor, targets: torch.Tensor
    ) -> torch.Tensor:
        valid = targets >= 0
        if valid.sum() == 0:
            return torch.tensor(0.0, device=logits.device)
        bce = F.binary_cross_entropy_with_logits(
            logits, targets.clamp(min=0).float(), reduction="none"
        )
        p = torch.sigmoid(logits)
        p_t = torch.where(targets == 1, p, 1 - p)
        focal = (1 - p_t) ** self.gamma
        if self.alpha is not None:
            alpha_t = torch.where(
                targets == 1, self.alpha, 1 - self.alpha
            )
            focal = alpha_t * focal
        return (bce * focal * valid).sum() / valid.sum()


def dag_constraint_loss(
    probs: torch.Tensor, parent_idx: torch.Tensor, child_idx: torch.Tensor
) -> torch.Tensor:
    """惩罚子节点概率大于父节点的情形。parent_idx/child_idx 为标签索引对。"""
    if parent_idx.numel() == 0:
        return torch.tensor(0.0, device=probs.device)
    violation = F.relu(
        probs[:, child_idx] - probs[:, parent_idx]
    )
    return violation.pow(2).mean()
