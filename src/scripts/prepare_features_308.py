"""T2.1-308 特征准备（不含 ESM）：代表 CDS/蛋白、k-mer 频谱与结构特征。

CDS 从 WSL 本地解压数据切（快），蛋白从 G 盘 protein.faa.gz 建索引，
两者均带缓存。输出到 features_308，与 25 株的 features 分开。
用法（WSL panpath-ml）：python src/scripts/prepare_features_308.py
"""
from __future__ import annotations
# --- portable work root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable work root ---

import json
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

import numpy as np
import torch

from panpath.features import (
    batch_kmer_spectra,
    build_protein_index,
    structural_features,
)
from panpath.features.cds_io import extract_genome_cds
from panpath.features.functional_labels import parse_fasta, write_fasta

GENOME_DIR = PROJECT_ROOT / "data" / "01_raw" / "genomes"
LOCAL_INPUT = (_WORK / "panpath308/input")
PROC_DIR = PROJECT_ROOT / "data" / "03_processed"
FEAT_DIR = PROC_DIR / "features_308"
GRAPH_JSON = (
    PROJECT_ROOT / "graphs/gene_graph_308/ppanggolin_run/pangenomeGraph.json"
)

def main() -> None:
    data = torch.load(PROC_DIR / "pangenome_pyg_308.pt", weights_only=False)
    node_ids = list(data.node_id)
    n = data.num_nodes

    graph = json.load(open(GRAPH_JSON, encoding="utf-8"))
    wp_names = [node["name"] for node in graph["nodes"]]

    # 节点 id 是 PPanGGOLiN 内部生成 id（GCF_xxx_CDS_nnn），不能直接定位 CDS；
    # 从 genomes 实例取一个代表基因的 gene key（即 locus_tag）来定位。
    def rep_locus_of(node: dict) -> str:
        for contigs in node.get("genomes", {}).values():
            for genes in contigs.values():
                return next(iter(genes), "")
        return ""

    rep_loci = [rep_locus_of(node) for node in graph["nodes"]]

    # 1. 代表 CDS：从本地解压数据构建（带缓存）
    cds_cache = PROC_DIR / "rep_cds_308.fasta.gz"
    if cds_cache.exists():
        cds_index = parse_fasta(cds_cache)
        print(f"读取 CDS 缓存: {len(cds_index)} 条")
    else:
        cds_index = {}
        for sub in sorted(LOCAL_INPUT.iterdir()):
            fna = sub / f"{sub.name}_genomic.fna"
            gff = sub / f"{sub.name}_genomic.gff"
            cds_index.update(extract_genome_cds(fna, gff))
        write_fasta(cds_cache, cds_index)
    rep_cds = [cds_index.get(locus, "") for locus in rep_loci]
    miss_cds = sum(1 for x in rep_cds if not x)
    print(f"代表 CDS 关联缺失: {miss_cds}/{n}")

    # 2. 代表蛋白：全量蛋白索引（带缓存）
    prot_cache = PROC_DIR / "protein_index_308.fasta.gz"
    if prot_cache.exists():
        protein_index = parse_fasta(prot_cache)
        print(f"读取蛋白索引缓存: {len(protein_index)} 条")
    else:
        protein_index = build_protein_index(GENOME_DIR)
        write_fasta(prot_cache, protein_index)
    rep_protein = [protein_index.get(wp, "") for wp in wp_names]
    miss_pro = sum(1 for x in rep_protein if not x)
    print(f"代表蛋白关联缺失: {miss_pro}/{n}")

    # 3. k-mer 与结构特征
    print("计算 6-mer 哈希频谱 ...")
    kmer_mat = batch_kmer_spectra(rep_cds, k=6, bins=512)
    struct_mat = structural_features(data).numpy()

    FEAT_DIR.mkdir(parents=True, exist_ok=True)
    np.save(FEAT_DIR / "kmer_features.npy", kmer_mat)
    np.save(FEAT_DIR / "structural_features.npy", struct_mat)
    with open(FEAT_DIR / "representative_proteins.txt", "w", encoding="utf-8") as fh:
        for nid, pro in zip(node_ids, rep_protein):
            fh.write(f"{nid}\t{pro}\n")

    print("=== 308 特征准备完成 ===")
    print(f"kmer: {kmer_mat.shape}；结构: {struct_mat.shape}")
    print(f"非零 kmer 行: {int((kmer_mat.sum(1) > 0).sum())}/{n}")

if __name__ == "__main__":
    main()
