"""多模态节点特征管线：蛋白语义、k-mer 组成、结构统计与门控融合。"""
from panpath.features.cds_io import build_cds_index, reverse_complement
from panpath.features.esm_embed import ESMEmbedder
from panpath.features.fusion import GatedFusion
from panpath.features.kmer import batch_kmer_spectra, kmer_spectrum
from panpath.features.protein_io import build_protein_index
from panpath.features.structural import structural_features

__all__ = [
    "ESMEmbedder",
    "GatedFusion",
    "build_cds_index",
    "build_protein_index",
    "batch_kmer_spectra",
    "kmer_spectrum",
    "reverse_complement",
    "structural_features",
]
