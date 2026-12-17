"""PanPath 数据层：解析 PPanGGOLiN / minigraph 输出，构建标准化图数据。

本模块只负责读取与规整，不做特征计算与建模，保证各下游组件复用同一套数据口径。
"""
from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np


@dataclass
class PangenomeData:
    """基因家族级泛基因组的标准化容器。

    Attributes
    ----------
    node_ids : 节点（基因家族）字符串 id，顺序即节点索引。
    node2idx : 家族 id 到整数索引的映射。
    partition : 每个节点的分区标签 persistent/shell/cloud。
    product : 每个节点的代表功能描述。
    length : 每个节点的代表基因长度（nt）。
    nb_genes : 每个家族包含的基因实例数。
    edge_index : 2 x E 整数数组，无向边按双向写入。
    edge_weight : 每条有向边对应的邻接基因组数。
    pav : N x G 的 0/1 存在矩阵，列对应 genome_names。
    genome_names : PAV 列对应的基因组 id。
    walks : 基因组 id -> 各 contig 的基因家族索引路径（list[list[int]]），
            由 PPanGGOLiN 节点实例按 contig 与 position 排序重建。
    """

    node_ids: list[str]
    node2idx: dict[str, int]
    partition: list[str]
    product: list[str]
    length: np.ndarray
    nb_genes: np.ndarray
    edge_index: np.ndarray
    edge_weight: np.ndarray
    pav: np.ndarray
    genome_names: list[str]
    walks: dict[str, list[int]]

    @property
    def num_nodes(self) -> int:
        return len(self.node_ids)

    @property
    def num_edges(self) -> int:
        return self.edge_index.shape[1]


def load_pangenome_graph(graph_json: str | Path) -> dict:
    """解析 PPanGGOLiN 导出的 node-link JSON。"""
    with open(graph_json, "r", encoding="utf-8") as fh:
        raw = json.load(fh)
    if "nodes" not in raw or "links" not in raw:
        raise ValueError("pangenome graph JSON 缺少 nodes/links 字段")
    return raw


def load_pav(rtab_path: str | Path) -> tuple[np.ndarray, list[str], list[str]]:
    """解析 gene_presence_absence.Rtab。

    返回 (家族 id 列表, 基因组列名, 0/1 矩阵)。
    """
    rows: list[list[int]] = []
    gene_ids: list[str] = []
    with open(rtab_path, "r", encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        genome_cols = header[1:]
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            gene_ids.append(parts[0])
            rows.append([int(x) for x in parts[1:]])
    matrix = np.asarray(rows, dtype=np.int8)
    return gene_ids, genome_cols, matrix


def _parse_gaf_path(path_field: str) -> list[str]:
    """把 GAF 节点路径 '>s1>s2<s5' 解析为带方向的节点 id 列表（保留方向符号）。"""
    tokens: list[str] = []
    cur = ""
    for ch in path_field:
        if ch in (">", "<"):
            if cur:
                tokens.append(cur)
            cur = ch
        else:
            cur += ch
    if cur:
        tokens.append(cur)
    # 分离方向与节点 id
    return [t[1:] for t in tokens if len(t) > 1]


def load_walks(gaf_path: str | Path) -> dict[str, list[str]]:
    """从节点坐标 GAF 重建每条 query 序列的节点 id 游走。

    同一基因组的多条 contig 路径分别保留，键为 query 序列名。
    """
    walks: dict[str, list[str]] = {}
    with open(gaf_path, "r", encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6:
                continue
            query = parts[0]
            node_ids = _parse_gaf_path(parts[5])
            if node_ids:
                walks[query] = node_ids
    return walks


def reconstruct_gene_walks(
    nodes: list[dict], node2idx: dict[str, int]
) -> dict[str, list[list[int]]]:
    """从 PPanGGOLiN 节点的基因组实例重建每个基因组的基因家族路径。

    节点的 genomes 结构为 genomes[genome][contig][gene] = {position, strand,...}。
    收集 (contig, position, family_idx) 后按基因组分组、contig 与 position 排序，
    每个 contig 输出一条家族索引路径。
    """
    # genome -> contig -> list[(position, family_idx)]
    bucket: dict[str, dict[str, list[tuple[int, int]]]] = {}
    for node in nodes:
        family_idx = node2idx[node["id"]]
        for genome, contigs in node.get("genomes", {}).items():
            bucket.setdefault(genome, {})
            for contig, genes in contigs.items():
                bucket[genome].setdefault(contig, [])
                for gene_inst in genes.values():
                    pos = int(gene_inst.get("position", 0))
                    bucket[genome][contig].append((pos, family_idx))

    walks: dict[str, list[list[int]]] = {}
    for genome, contigs in bucket.items():
        contig_paths: list[list[int]] = []
        for contig in sorted(contigs):
            ordered = sorted(contigs[contig], key=lambda x: x[0])
            path = [fam for _, fam in ordered]
            if path:
                contig_paths.append(path)
        if contig_paths:
            walks[genome] = contig_paths
    return walks


def build_pangenome_data(
    graph_json: str | Path,
    rtab_path: str | Path,
) -> PangenomeData:
    """整合 PPanGGOLiN 图与 PAV，生成统一的 PangenomeData。

    节点顺序以 pangenome graph JSON 为准，PAV 与基因家族路径都对齐到该索引空间。
    序列图（minigraph）的节点 walk 属于另一套 id 空间，需经双尺度对齐后单独处理。
    """
    graph = load_pangenome_graph(graph_json)
    nodes = graph["nodes"]
    links = graph["links"]

    node_ids = [n["id"] for n in nodes]
    node2idx = {nid: i for i, nid in enumerate(node_ids)}

    partition = [n.get("partition", "unknown") for n in nodes]
    product = [n.get("product", "") for n in nodes]
    length = np.asarray(
        [n.get("length", 0) for n in nodes], dtype=np.int64
    )
    # 清洗：个别 cloud 节点记录了负长度（坐标/链方向异常），取绝对值；
    # 非正或明显超长（>10000 nt）的用全集中位数兜底，避免 log1p 产生 NaN。
    length = np.abs(length)
    valid_len = length[(length > 0) & (length <= 10000)]
    median_len = int(np.median(valid_len)) if valid_len.size else 1000
    length = np.where(
        (length > 0) & (length <= 10000), length, median_len
    ).astype(np.int64)
    nb_genes = np.asarray([n.get("nb_genes", 0) for n in nodes], dtype=np.int64)

    # 无向边：每条 link 写双向；weight 表示存在该邻接的基因组数
    src, dst, w = [], [], []
    for edge in links:
        s = node2idx[edge["source"]]
        t = node2idx[edge["target"]]
        weight = int(edge.get("weight", 1))
        src.extend([s, t])
        dst.extend([t, s])
        w.extend([weight, weight])
    edge_index = np.asarray([src, dst], dtype=np.int64)
    edge_weight = np.asarray(w, dtype=np.int64)

    # PAV：按 graph 节点 id 重排 Rtab 行，保证索引一致
    rtab_genes, genome_cols, rtab_mat = load_pav(rtab_path)
    rtab_pos = {g: i for i, g in enumerate(rtab_genes)}
    pav = np.zeros((len(node_ids), len(genome_cols)), dtype=np.int8)
    for i, nid in enumerate(node_ids):
        if nid in rtab_pos:
            pav[i] = rtab_mat[rtab_pos[nid]]

    # 基因家族路径：从节点基因组实例重建
    walks = reconstruct_gene_walks(nodes, node2idx)

    return PangenomeData(
        node_ids=node_ids,
        node2idx=node2idx,
        partition=partition,
        product=product,
        length=length,
        nb_genes=nb_genes,
        edge_index=edge_index,
        edge_weight=edge_weight,
        pav=pav,
        genome_names=genome_cols,
        walks=walks,
    )
