"""T2.1 特征准备（不含 ESM）：CDS/蛋白索引、k-mer 频谱与结构特征。

先验证节点代表序列的关联覆盖率，确认无误后再由单独脚本运行 ESM-2。
用法（WSL panpath-ml）：python src/scripts/prepare_features.py
"""
from __future__ import annotations

import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

import numpy as np
import torch

from panpath.features import (
    build_cds_index,
    build_protein_index,
    batch_kmer_spectra,
    structural_features,
)

GENOME_DIR = PROJECT_ROOT / "data" / "01_raw" / "genomes"
PROC_DIR = PROJECT_ROOT / "data" / "03_processed"
FEAT_DIR = PROC_DIR / "features"


def main() -> None:
    data = torch.load(PROC_DIR / "pangenome_pyg.pt", weights_only=False)
    num_nodes = data.num_nodes

    print("构建 CDS 与蛋白序列索引 ...")
    cds_index = build_cds_index(GENOME_DIR)
    protein_index = build_protein_index(GENOME_DIR)
    print(f"CDS 索引: {len(cds_index)} 条；蛋白索引: {len(protein_index)} 条")

    # 节点代表序列：CDS 用节点 id（代表 locus），蛋白用节点 name（WP id）
    rep_cds, rep_protein, missing_cds, missing_pro = [], [], 0, 0
    for i, node_id in enumerate(data.node_id):
        cds = cds_index.get(node_id, "")
        wp = data.node_id  # placeholder, 真正 WP id 从 name 取
        if cds:
            rep_cds.append(cds)
        else:
            rep_cds.append("")
            missing_cds += 1

    # 节点代表蛋白 id 存在 build_pyg 时未单独存，用 product 无法定位，
    # 这里从 graph 重建的 name 已在 pangenome 数据；改为读取 graph JSON 的 name
    import json
    graph_json = (
        PROJECT_ROOT / "graphs/gene_graph/ppanggolin_run/pangenomeGraph.json"
    )
    graph = json.load(open(graph_json, encoding="utf-8"))
    wp_names = [n["name"] for n in graph["nodes"]]

    for wp in wp_names:
        pro = protein_index.get(wp, "")
        if pro:
            rep_protein.append(pro)
        else:
            rep_protein.append("")
            missing_pro += 1

    print(f"CDS 关联缺失: {missing_cds}/{num_nodes}")
    print(f"蛋白关联缺失: {missing_pro}/{num_nodes}")

    # k-mer 频谱（缺失序列得到全 0 向量）
    print("计算 6-mer 哈希频谱 ...")
    kmer_mat = batch_kmer_spectra(rep_cds, k=6, bins=512)

    # 结构特征
    struct_mat = structural_features(data).numpy()

    FEAT_DIR.mkdir(parents=True, exist_ok=True)
    np.save(FEAT_DIR / "kmer_features.npy", kmer_mat)
    np.save(FEAT_DIR / "structural_features.npy", struct_mat)
    # 保存代表蛋白序列，供 ESM 脚本使用
    with open(FEAT_DIR / "representative_proteins.txt", "w", encoding="utf-8") as fh:
        for node_id, pro in zip(data.node_id, rep_protein):
            fh.write(f"{node_id}\t{pro}\n")

    print("=== 特征准备完成 ===")
    print(f"kmer 矩阵: {kmer_mat.shape}；结构矩阵: {struct_mat.shape}")
    print(f"非零 kmer 行: {int((kmer_mat.sum(1) > 0).sum())}/{num_nodes}")


if __name__ == "__main__":
    main()
