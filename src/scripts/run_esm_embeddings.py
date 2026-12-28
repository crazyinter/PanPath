"""T2.1 ESM-2 语义流：对节点代表蛋白生成均值嵌入并保存。

首次运行自动下载 esm2_t33_650M_UR50D 权重；随后在 GPU 批量推理。
用法（WSL panpath-ml）：python src/scripts/run_esm_embeddings.py
"""
from __future__ import annotations

import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

import numpy as np
import torch

from panpath.features import ESMEmbedder

FEAT_DIR = PROJECT_ROOT / "data" / "03_processed" / "features"


def main() -> None:
    node_ids, sequences = [], []
    with open(FEAT_DIR / "representative_proteins.txt", encoding="utf-8") as fh:
        for line in fh:
            nid, seq = line.rstrip("\n").split("\t")
            node_ids.append(nid)
            sequences.append(seq)

    print(f"待嵌入蛋白数: {len(sequences)}；加载 ESM-2（首次需下载权重）...")
    embedder = ESMEmbedder("esm2_t33_650M_UR50D")
    print(f"模型就绪，嵌入维度: {embedder.embed_dim}，设备: {embedder.device}")

    embeddings = embedder.embed(node_ids, sequences, batch_size=16)
    emb = embeddings.numpy().astype(np.float32)

    out_path = FEAT_DIR / "esm_features.npy"
    np.save(out_path, emb)
    print("=== ESM-2 嵌入完成 ===")
    print(f"矩阵形状: {emb.shape}；已保存: {out_path}")
    print(f"NaN 检查: {bool(np.isnan(emb).any())}")


if __name__ == "__main__":
    main()
