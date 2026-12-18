"""T2.x 真实功能标签构建：CARD（蛋白）+ VFDB/MetaVF（核酸）-> 层次化多标签矩阵。

流程
----
1. 读取 pangenome_pyg.pt 的节点顺序，准备代表蛋白与代表 CDS 两个 query。
2. 分别与 CARD 合并蛋白、MetaVF eVFGC 核酸做 MMseqs2 同源比对。
3. 命中经 ARO/VFG 索引映射到受控标签，按"分域掩码"生成标签矩阵：
   某节点只在被对应数据库覆盖的域内才给明确 0/1，未观测域保持 -1。
4. 落盘标签矩阵、标签名与逐节点溯源证据。

用法（WSL panpath-ml）：python src/scripts/build_functional_labels.py
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

import numpy as np
import torch

from panpath.features import (
    LABEL_NAMES,
    build_cds_index,
    filter_hits,
    load_aro_index,
    load_card_proteins,
    load_protein_to_aro,
    load_vf_index,
    map_aro_to_labels,
    map_vf_to_labels,
    parse_m8,
    run_mmseqs,
    vfg_from_header,
)
from panpath.features.functional_labels import parse_fasta, write_fasta
from panpath.features.cds_io import extract_genome_cds

MMSEQS_BIN = "/root/miniforge3/envs/panpath-graph/bin/mmseqs"
GENOME_DIR = PROJECT_ROOT / "data" / "01_raw" / "genomes"
PROC_DIR = PROJECT_ROOT / "data" / "03_processed"
EXT_DIR = PROJECT_ROOT / "data" / "04_external"
WORK_DIR = Path("/tmp/panpath_funclabel")

# 同源判定阈值
PROTEIN_THRESH = dict(min_ident=0.40, min_qcov=0.70, max_evalue=1e-5)
NUCLEOTIDE_THRESH = dict(min_ident=0.70, min_qcov=0.70, max_evalue=1e-5)


def main() -> None:
    data = torch.load(PROC_DIR / "pangenome_pyg.pt", weights_only=False)
    node_ids = list(data.node_id)
    n = len(node_ids)
    WORK_DIR.mkdir(parents=True, exist_ok=True)

    # ---- 1. 准备 query：代表蛋白（两列 TSV：node_id\t序列）----
    rep_prot: dict[str, str] = {}
    with open(PROC_DIR / "features" / "representative_proteins.txt", "rt") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) == 2 and parts[1]:
                rep_prot[parts[0]] = parts[1]
    query_prot = {nid: rep_prot[nid] for nid in node_ids if rep_prot.get(nid)}
    q_prot_fasta = WORK_DIR / "query_proteins.fasta"
    write_fasta(q_prot_fasta, query_prot)
    print(f"代表蛋白 query: {len(query_prot)} 条")

    # ---- 2. 准备 query：代表 CDS（切当前 25 株，带缓存）----
    cds_cache = PROC_DIR / "rep_cds.fasta.gz"
    if cds_cache.exists():
        cds_index = parse_fasta(cds_cache)
        print(f"读取代表 CDS 缓存: {len(cds_index)} 条")
    else:
        with open(PROC_DIR / "selected_genomes.csv", "rt") as fh:
            accessions = [row["accession"] for row in csv.DictReader(fh)]
        print(f"从 {len(accessions)} 个基因组切 CDS ...")
        cds_index = {}
        for acc in accessions:
            gdir = GENOME_DIR / acc
            fna = next(gdir.glob("*_genomic.fna*"))
            gff = next(gdir.glob("*_genomic.gff*"))
            cds_index.update(extract_genome_cds(fna, gff))
        write_fasta(cds_cache, cds_index)
    query_cds = {nid: cds_index[nid] for nid in node_ids if cds_index.get(nid)}
    q_cds_fasta = WORK_DIR / "query_cds.fasta"
    write_fasta(q_cds_fasta, query_cds)
    print(f"代表 CDS query: {len(query_cds)} 条；CDS 索引 {len(cds_index)} 条")

    # ---- 3. 准备 target ----
    card_proteins = load_card_proteins(EXT_DIR / "card")
    t_card_fasta = WORK_DIR / "card_proteins.fasta"
    write_fasta(t_card_fasta, card_proteins)
    print(f"CARD 蛋白 target: {len(card_proteins)} 条")

    vf_fasta = EXT_DIR / "eVFGC.fasta.gz"

    # ---- 4. MMseqs2 比对 ----
    print("运行 CARD 蛋白比对 ...")
    card_work = WORK_DIR / "card"
    m8_card = run_mmseqs(q_prot_fasta, t_card_fasta, card_work, MMSEQS_BIN,
                         sensitivity=5.7)
    card_hits = parse_m8(m8_card)

    print("运行 VFDB 核酸比对 ...")
    vf_work = WORK_DIR / "vfdb"
    m8_vf = run_mmseqs(q_cds_fasta, vf_fasta, vf_work, MMSEQS_BIN,
                       sensitivity=5.7, search_type=3)
    vf_hits = parse_m8(m8_vf)

    # 复制 m8 到 G 盘留档
    arch = PROC_DIR / "functional_label_m8"
    arch.mkdir(exist_ok=True)
    Path(arch / "card_hits.m8").write_text(Path(m8_card).read_text())
    Path(arch / "vfdb_hits.m8").write_text(Path(m8_vf).read_text())

    # ---- 5. 索引与标签映射 ----
    aro_index = load_aro_index(EXT_DIR / "card")
    prot2aro = load_protein_to_aro(EXT_DIR / "card")
    vf_index = load_vf_index(EXT_DIR / "VF_info_file")
    label_pos = {name: i for i, name in enumerate(LABEL_NAMES)}

    label_mat = np.full((n, len(LABEL_NAMES)), -1, dtype=np.int8)
    evidence: dict[str, dict] = {}

    # CARD 部分
    for i, nid in enumerate(node_ids):
        hits = filter_hits(card_hits.get(nid, []), **PROTEIN_THRESH)
        if not hits:
            continue
        node_labels = set()
        hit_records = []
        for h in hits:
            aro_acc = prot2aro.get(h.target, "")
            aro = aro_index.get(aro_acc)
            if aro is None:
                continue
            node_labels |= map_aro_to_labels(aro)
            hit_records.append(
                {
                    "target": h.target,
                    "aro": aro_acc,
                    "pident": round(h.pident, 2),
                    "qcov": round(h.qcov, 3),
                    "evalue": h.evalue,
                    "aro_name": aro.name,
                }
            )
        if not node_labels:
            continue
        # 域 + 6 个机制标签：覆盖域内给明确 0/1
        label_mat[i, label_pos["AMR"]] = 1
        for mech in LABEL_NAMES[2:8]:
            label_mat[i, label_pos[mech]] = 1 if mech in node_labels else 0
        evidence[nid] = {"card": hit_records}

    # VFDB 部分
    for i, nid in enumerate(node_ids):
        hits = filter_hits(vf_hits.get(nid, []), **NUCLEOTIDE_THRESH)
        if not hits:
            continue
        node_labels = set()
        hit_records = []
        for h in hits:
            vfg = vfg_from_header(h.target)
            vf = vf_index.get(vfg)
            if vf is None:
                continue
            node_labels |= map_vf_to_labels(vf)
            hit_records.append(
                {
                    "target": h.target,
                    "pident": round(h.pident, 2),
                    "qcov": round(h.qcov, 3),
                    "evalue": h.evalue,
                    "vf_name": vf.vf_name,
                    "prophage": vf.prophage,
                    "plasmid": vf.plasmid,
                }
            )
        if not node_labels:
            continue
        label_mat[i, label_pos["Virulence"]] = 1
        for vfl in LABEL_NAMES[8:]:
            label_mat[i, label_pos[vfl]] = 1 if vfl in node_labels else 0
        evidence.setdefault(nid, {})
        evidence[nid]["vfdb"] = hit_records

    # 域标签阴性：仅命中一个域时，另一域给明确 0
    for i in range(n):
        if label_mat[i, label_pos["AMR"]] == 1 and label_mat[i, label_pos["Virulence"]] == -1:
            label_mat[i, label_pos["Virulence"]] = 0
        if label_mat[i, label_pos["Virulence"]] == 1 and label_mat[i, label_pos["AMR"]] == -1:
            label_mat[i, label_pos["AMR"]] = 0

    # ---- 6. 落盘 ----
    np.save(PROC_DIR / "features" / "functional_labels.npy", label_mat)
    with open(PROC_DIR / "features" / "functional_label_names.json", "w") as fh:
        json.dump(LABEL_NAMES, fh, ensure_ascii=False, indent=2)
    with open(PROC_DIR / "features" / "functional_label_evidence.json", "w") as fh:
        json.dump(evidence, fh, ensure_ascii=False, indent=2)

    # ---- 7. 统计 ----
    covered = (label_mat != -1).any(axis=1).sum()
    print("\n=== 真实功能标签统计 ===")
    print(f"节点总数 {n}，至少被一个数据库覆盖 {covered}（{covered/n:.1%}）")
    print(f"同时命中两个域: {((label_mat[:,0]==1)&(label_mat[:,1]==1)).sum()}")
    for j, name in enumerate(LABEL_NAMES):
        pos_n = int((label_mat[:, j] == 1).sum())
        print(f"  {name:28s} 正样本 {pos_n}")


if __name__ == "__main__":
    main()
