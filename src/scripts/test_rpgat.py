"""冒烟测试：关系构建 + R-PGAT 前向传播。

用法（WSL panpath-ml）：python src/scripts/test_rpgat.py
"""
from __future__ import annotations

import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

import torch

from panpath.wp2_annotation import RPGATConv, build_relation_edge_index


def main() -> None:
    data = torch.load(
        PROJECT_ROOT / "data/03_processed/pangenome_pyg.pt",
        weights_only=False,
    )
    edge_index, rel_type, num_relations, edge_w = build_relation_edge_index(
        data.edge_index, data.pav, top_k=10
    )
    print(
        f"合并边数: {edge_index.shape[1]}；关系数: {num_relations}"
    )
    print("各关系边计数:", {
        "skeleton": int((rel_type == 0).sum()),
        "cooccur": int((rel_type == 1).sum()),
    })

    torch.manual_seed(0)
    x = torch.randn(data.num_nodes, 64)
    conv1 = RPGATConv(64, 32, num_relations, heads=4, dropout=0.1)
    conv2 = RPGATConv(128, 16, num_relations, heads=2, dropout=0.1)

    h = conv1(x, edge_index, rel_type, edge_w)
    print(f"第1层输出: {h.shape}（预期 {data.num_nodes} x 128）")
    h = torch.relu(h)
    h = conv2(h, edge_index, rel_type, edge_w)
    print(f"第2层输出: {h.shape}（预期 {data.num_nodes} x 32）")
    print(f"NaN: {torch.isnan(h).any().item()}；有限值: {torch.isfinite(h).all().item()}")
    assert h.shape == (data.num_nodes, 32)
    assert torch.isfinite(h).all()
    print("R-PGAT 冒烟测试通过")


if __name__ == "__main__":
    main()
