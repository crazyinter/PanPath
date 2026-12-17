"""反向互补归一化的 k-mer 哈希频谱特征。

对每条序列，每个 k-mer 与其反向互补取规范形式（字典序较小者），
再经确定性哈希映射到固定 bin，统计并 L1 归一化，得到双链等价的组成向量。
"""
from __future__ import annotations

import hashlib

import numpy as np

from panpath.features.cds_io import reverse_complement


def _stable_hash(token: str) -> int:
    digest = hashlib.blake2b(token.encode("utf-8"), digest_size=8).digest()
    return int.from_bytes(digest, "big")


def kmer_spectrum(
    seq: str, k: int = 6, bins: int = 512, normalize: bool = True
) -> np.ndarray:
    """计算单条核酸序列的规范 k-mer 哈希频谱。"""
    vec = np.zeros(bins, dtype=np.float32)
    seq = seq.upper()
    n = len(seq)
    if n < k:
        return vec
    for i in range(n - k + 1):
        kmer = seq[i : i + k]
        if "N" in kmer:
            continue
        canon = min(kmer, reverse_complement(kmer))
        vec[_stable_hash(canon) % bins] += 1.0
    if normalize and vec.sum() > 0:
        vec /= vec.sum()
    return vec


def batch_kmer_spectra(
    sequences: list[str], k: int = 6, bins: int = 512
) -> np.ndarray:
    """批量计算 k-mer 频谱，返回 N x bins 矩阵。"""
    out = np.zeros((len(sequences), bins), dtype=np.float32)
    for i, seq in enumerate(sequences):
        out[i] = kmer_spectrum(seq, k=k, bins=bins)
    return out
