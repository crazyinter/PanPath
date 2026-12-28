"""T2.x-308 真实功能标签：308 大图节点经 CARD（蛋白）/VFDB（核酸）同源比对赋标签。

与 25 株版的差异：大图节点 id 是内部 id（GCF_xxx_CDS_nnn），
代表 CDS 需经 graph 节点 genomes 实例的 locus_tag 从全量 CDS 缓存定位。
输出到 features_308。用法（WSL panpath-ml）：
    python src/scripts/build_functional_labels_308.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

import numpy as np
import torch

from panpath.features import (
    LABEL_NAMES,
    filter_hits,
    load_protein_to_aro,
    load_aro_index,
    load_vf_index,
    map_aro_to_labels,
    map_vf_to_labels,
    parse_m8,
    run_mmseqs,
    vfg_from_header,
)
from panpath.features.functional_labels import parse_fasta, write_fasta

MMSEQS_BIN = "/root/miniforge3/envs/panpath-graph/bin/mmseqs"
PROC_DIR = PROJECT_ROOT / "data" / "03_processed"
EXT_DIR = PROJECT_ROOT / "data" / "04_external"
FEAT_DIR = PROC_DIR / "features_308"
GRAPH_JSON = (
    PROJECT_ROOT / "graphs/gene_graph_308/ppanggolin_run/pangenomeGraph.json"
)
WORK_DIR = Path("/tmp/panpath_funclabel_308")

PROTEIN_THRESH = dict(min_ident=0.40, min_qcov=0.70, max_evalue=1e-5)
NUCLEOTIDE_THRESH = dict(min_ident=0.70, min_qcov=0.70, max_evalue=1e-5)


def rep_locus_of(node: dict) -> str:
    for contigs in node.get("genomes", {}).values():
        for genes in contigs.values():
            return next(iter(genes), "")
    return ""


def main() -> None:
    data = torch.load(PROC_DIR / "pangenome_pyg_308.pt", weights_only=False)
    node_ids = list(data.node_id)
    n = len(node_ids)
    WORK_DIR.mkdir(parents=True, exist_ok=True)

    graph = json.load(open(GRAPH_JSON, encoding="utf-8"))
    rep_loci = [rep_locus_of(node) for node in graph["nodes"]]

    # 1. 蛋白 query（representative_proteins.txt，key 为内部 node_id）
    rep_prot: dict[str, str] = {}
    with open(FEAT_DIR / "representative_proteins.txt") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) == 2 and parts[1]:
                rep_prot[parts[0]] = parts[1]
    q_prot = WORK_DIR / "query_proteins.fasta"
    write_fasta(q_prot, rep_prot)

    # 2. CDS query：经 locus 从全量 CDS 缓存取，query id 用内部 node_id
    cds_all = parse_fasta(PROC_DIR / "rep_cds_308.fasta.gz")
    q_cds_records = {
        nid: cds_all[locus]
        for nid, locus in zip(node_ids, rep_loci)
        if cds_all.get(locus)
    }
    q_cds = WORK_DIR / "query_cds.fasta"
    write_fasta(q_cds, q_cds_records)
    print(f"蛋白 query {len(rep_prot)}；CDS query {len(q_cds_records)}")

    # 3. target
    card_proteins = {}
    for fasta in sorted((EXT_DIR / "card").glob("protein_fasta_*.fasta")):
        card_proteins.update(parse_fasta(fasta))
    t_card = WORK_DIR / "card_proteins.fasta"
    write_fasta(t_card, card_proteins)

    # 4. 比对
    m8_card = run_mmseqs(q_prot, t_card, WORK_DIR / "card", MMSEQS_BIN,
                         sensitivity=5.7)
    m8_vf = run_mmseqs(q_cds, EXT_DIR / "eVFGC.fasta.gz", WORK_DIR / "vfdb",
                       MMSEQS_BIN, sensitivity=5.7, search_type=3)
    card_hits = parse_m8(m8_card)
    vf_hits = parse_m8(m8_vf)

    arch = PROC_DIR / "functional_label_m8_308"
    arch.mkdir(exist_ok=True)
    (arch / "card_hits.m8").write_text(Path(m8_card).read_text())
    (arch / "vfdb_hits.m8").write_text(Path(m8_vf).read_text())

    # 5. 映射
    aro_index = load_aro_index(EXT_DIR / "card")
    prot2aro = load_protein_to_aro(EXT_DIR / "card")
    vf_index = load_vf_index(EXT_DIR / "VF_info_file")
    label_pos = {name: i for i, name in enumerate(LABEL_NAMES)}

    label_mat = np.full((n, len(LABEL_NAMES)), -1, dtype=np.int8)
    evidence: dict[str, dict] = {}

    for i, nid in enumerate(node_ids):
        hits = filter_hits(card_hits.get(nid, []), **PROTEIN_THRESH)
        if not hits:
            continue
        node_labels, recs = set(), []
        for h in hits:
            aro = aro_index.get(prot2aro.get(h.target, ""))
            if aro is None:
                continue
            node_labels |= map_aro_to_labels(aro)
            recs.append({"target": h.target, "aro": aro.aro,
                         "pident": round(h.pident, 2),
                         "qcov": round(h.qcov, 3), "aro_name": aro.name})
        if not node_labels:
            continue
        label_mat[i, label_pos["AMR"]] = 1
        for mech in LABEL_NAMES[2:8]:
            label_mat[i, label_pos[mech]] = 1 if mech in node_labels else 0
        evidence[nid] = {"card": recs}

    for i, nid in enumerate(node_ids):
        hits = filter_hits(vf_hits.get(nid, []), **NUCLEOTIDE_THRESH)
        if not hits:
            continue
        node_labels, recs = set(), []
        for h in hits:
            vf = vf_index.get(vfg_from_header(h.target))
            if vf is None:
                continue
            node_labels |= map_vf_to_labels(vf)
            recs.append({"target": h.target, "pident": round(h.pident, 2),
                         "qcov": round(h.qcov, 3), "vf_name": vf.vf_name,
                         "prophage": vf.prophage, "plasmid": vf.plasmid})
        if not node_labels:
            continue
        label_mat[i, label_pos["Virulence"]] = 1
        for vfl in LABEL_NAMES[8:]:
            label_mat[i, label_pos[vfl]] = 1 if vfl in node_labels else 0
        evidence.setdefault(nid, {})
        evidence[nid]["vfdb"] = recs

    for i in range(n):
        if label_mat[i, 0] == 1 and label_mat[i, 1] == -1:
            label_mat[i, 1] = 0
        if label_mat[i, 1] == 1 and label_mat[i, 0] == -1:
            label_mat[i, 0] = 0

    np.save(FEAT_DIR / "functional_labels.npy", label_mat)
    with open(FEAT_DIR / "functional_label_names.json", "w") as fh:
        json.dump(LABEL_NAMES, fh, ensure_ascii=False, indent=2)
    with open(FEAT_DIR / "functional_label_evidence.json", "w") as fh:
        json.dump(evidence, fh, ensure_ascii=False, indent=2)

    covered = (label_mat != -1).any(axis=1).sum()
    print("\n=== 308 真实标签统计 ===")
    print(f"覆盖 {covered}/{n}（{covered/n:.1%}）；双域 "
          f"{((label_mat[:,0]==1)&(label_mat[:,1]==1)).sum()}")
    for j, name in enumerate(LABEL_NAMES):
        print(f"  {name:28s} 正样本 {int((label_mat[:,j]==1).sum())}")


if __name__ == "__main__":
    main()
