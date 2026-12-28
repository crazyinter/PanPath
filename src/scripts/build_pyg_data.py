"""把 PPanGGOLiN/minigraph 输出构建为 PyG Data 并保存。

用法（WSL panpath-ml 环境）：
    python src/scripts/build_pyg_data.py
"""
from __future__ import annotations

import sys
from pathlib import Path

# 保证未安装时也能导入 src 下的包
PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

import numpy as np
import torch
from torch_geometric.data import Data

from panpath.data import build_pangenome_data

GRAPH_DIR = PROJECT_ROOT / "graphs"
GENE_RUN = GRAPH_DIR / "gene_graph" / "ppanggolin_run"
SEQ_DIR = GRAPH_DIR / "sequence_graph"
OUT_DIR = PROJECT_ROOT / "data" / "03_processed"


def main() -> None:
    pdata = build_pangenome_data(
        graph_json=GENE_RUN / "pangenomeGraph.json",
        rtab_path=GENE_RUN / "gene_presence_absence.Rtab",
    )

    # 分区编码为整数，便于后续作为类别特征或分层抽样
    partition_map = {"persistent": 0, "shell": 1, "cloud": 2}
    partition_id = np.asarray(
        [partition_map.get(p, -1) for p in pdata.partition], dtype=np.int64
    )

    data = Data(
        x=None,  # 特征在 T2.1 填充
        edge_index=torch.from_numpy(pdata.edge_index),
        edge_weight=torch.from_numpy(pdata.edge_weight),
    )
    data.num_nodes = pdata.num_nodes
    data.node_id = pdata.node_ids
    data.partition_id = torch.from_numpy(partition_id)
    data.gene_length = torch.from_numpy(pdata.length)
    data.nb_genes = torch.from_numpy(pdata.nb_genes)
    data.pav = torch.from_numpy(pdata.pav.astype(np.float32))
    data.genome_names = pdata.genome_names
    data.walks = pdata.walks
    data.product = pdata.product

    # 一致性校验
    assert data.edge_index.max() < data.num_nodes, "边引用了不存在的节点"
    assert data.pav.shape[0] == data.num_nodes, "PAV 行数与节点数不一致"
    flat_walk = [
        i for contig_paths in data.walks.values() for path in contig_paths for i in path
    ]
    assert flat_walk and max(flat_walk) < data.num_nodes, "walk 引用了不存在的节点"
    walk_genes = sum(len(p) for ps in data.walks.values() for p in ps)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_path = OUT_DIR / "pangenome_pyg.pt"
    torch.save(data, out_path)

    print("=== PyG 图构建完成 ===")
    print(f"节点数: {data.num_nodes}")
    print(f"有向边数: {data.edge_index.shape[1]}（无向邻接 {data.edge_index.shape[1]//2}）")
    print(f"PAV: {data.pav.shape[0]} 家族 x {data.pav.shape[1]} 基因组")
    print(f"含路径基因组数: {len(data.walks)}，路径覆盖家族实例数: {walk_genes}")
    print("分区计数:", {
        "persistent": int((partition_id == 0).sum()),
        "shell": int((partition_id == 1).sum()),
        "cloud": int((partition_id == 2).sum()),
    })
    print(f"已保存: {out_path}")


if __name__ == "__main__":
    main()
