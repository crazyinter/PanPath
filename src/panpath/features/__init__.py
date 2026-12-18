"""多模态节点特征管线：蛋白语义、k-mer 组成、结构统计与门控融合。"""
from panpath.features.cds_io import build_cds_index, reverse_complement
from panpath.features.esm_embed import ESMEmbedder
from panpath.features.functional_labels import (
    LABEL_NAMES,
    Hit,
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
from panpath.features.fusion import GatedFusion
from panpath.features.kmer import batch_kmer_spectra, kmer_spectrum
from panpath.features.protein_io import build_protein_index
from panpath.features.structural import structural_features

__all__ = [
    "ESMEmbedder",
    "GatedFusion",
    "LABEL_NAMES",
    "Hit",
    "build_cds_index",
    "build_protein_index",
    "batch_kmer_spectra",
    "load_protein_to_aro",
    "filter_hits",
    "kmer_spectrum",
    "load_aro_index",
    "load_card_proteins",
    "load_vf_index",
    "map_aro_to_labels",
    "map_vf_to_labels",
    "parse_m8",
    "reverse_complement",
    "run_mmseqs",
    "structural_features",
    "vfg_from_header",
]
