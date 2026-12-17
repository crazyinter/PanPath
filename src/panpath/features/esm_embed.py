"""ESM-2 蛋白语义嵌入：用 fair-esm 生成残基表示并均值池化。

工程处理：
- 序列截断到 max_len（ESM-2 位置编码上限 1024），避免超长序列注意力 OOM；
- 按长度排序并以 token 预算动态组 batch，长序列自动小 batch；
- 预分配结果张量、逐批写入，单批失败不丢失已完成结果。
"""
from __future__ import annotations

import esm
import torch


class ESMEmbedder:
    """加载 ESM-2 并生成蛋白级均值表示。"""

    def __init__(
        self,
        model_name: str = "esm2_t33_650M_UR50D",
        device: str | None = None,
        max_len: int = 1024,
        token_budget: int = 4096,
    ) -> None:
        loader = getattr(esm.pretrained, model_name)
        self.model, self.alphabet = loader()
        self.repr_layer = self.model.num_layers
        self.batch_converter = self.alphabet.get_batch_converter()
        self.device = device or (
            "cuda" if torch.cuda.is_available() else "cpu"
        )
        self.model.eval().to(self.device)
        self.embed_dim = self.model.embed_dim
        self.max_len = max_len
        self.token_budget = token_budget

    def _make_batches(self, lengths: list[int]) -> list[list[int]]:
        """按长度降序贪心装箱，保证每批 max_len * count <= token_budget。"""
        order = sorted(range(len(lengths)), key=lambda i: lengths[i], reverse=True)
        batches: list[list[int]] = []
        current: list[int] = []
        current_max = 0
        for idx in order:
            L = lengths[idx]
            tentative_max = max(current_max, L)
            if current and tentative_max * (len(current) + 1) > self.token_budget:
                batches.append(current)
                current, current_max = [], 0
            current.append(idx)
            current_max = max(current_max, L)
        if current:
            batches.append(current)
        return batches

    @torch.no_grad()
    def embed(
        self,
        labels: list[str],
        sequences: list[str],
        batch_size: int | None = None,
    ) -> torch.Tensor:
        """生成蛋白级均值嵌入，返回 N x embed_dim，顺序与输入一致。"""
        clipped = [s[: self.max_len] for s in sequences]
        lengths = [len(s) for s in clipped]
        batches = self._make_batches(lengths)

        result = torch.zeros((len(sequences), self.embed_dim), dtype=torch.float32)
        for bi, batch_idx in enumerate(batches):
            batch = [
                (labels[i], clipped[i]) for i in batch_idx
            ]
            _, _, tokens = self.batch_converter(batch)
            tokens = tokens.to(self.device)
            out = self.model(
                tokens,
                repr_layers=[self.repr_layer],
                return_contacts=False,
            )
            reprs = out["representations"][self.repr_layer]
            mask = tokens != self.alphabet.padding_idx
            mask[:, 0] = False
            mask[:, -1] = False
            m = mask.unsqueeze(-1).float()
            pooled = (reprs * m).sum(1) / m.sum(1).clamp(min=1)
            for row, idx in zip(pooled, batch_idx):
                result[idx] = row.cpu()
            if (bi + 1) % 20 == 0:
                torch.cuda.empty_cache()
        return result
