"""CDS 核酸序列提取：根据 GFF 坐标从基因组 FASTA 切出编码序列。

支持反向互补（负链）与多段 CDS 拼接，输出 locus id -> 核酸序列。
"""
from __future__ import annotations

import gzip
from pathlib import Path

_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def reverse_complement(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def _open_text(path: str | Path):
    opener = gzip.open if str(path).endswith(".gz") else open
    return opener(path, "rt", encoding="utf-8")


def load_fasta_simple(fna_path: str | Path) -> dict[str, str]:
    """加载核酸 FASTA（可 gzip），返回 contig id -> 序列。"""
    records: dict[str, str] = {}
    current = None
    parts: list[str] = []
    with _open_text(fna_path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current is not None:
                    records[current] = "".join(parts)
                current = line[1:].split()[0]
                parts = []
            else:
                parts.append(line)
    if current is not None:
        records[current] = "".join(parts)
    return records


def _parse_gff_cds(gff_path: str | Path) -> dict[str, list[tuple]]:
    """提取 CDS 特征，返回 locus id -> [(contig, start, end, strand), ...]。

    坐标在 GFF 中为 1-based 闭区间，这里转为 0-based 半开区间。
    """
    cds: dict[str, list[tuple]] = {}
    with _open_text(gff_path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "CDS":
                continue
            attrs = dict(
                kv.split("=", 1) for kv in f[8].split(";") if "=" in kv
            )
            # NCBI GFF 的 CDS ID 形如 cds-WP_xxx，locus_tag 才是基因座标识，
            # 优先用 locus_tag，保证与泛基因组节点 id 对齐且不跨基因组覆盖
            locus = attrs.get("locus_tag") or attrs.get("ID", "")
            start = int(f[3]) - 1
            end = int(f[4])
            cds.setdefault(locus, []).append(
                (f[0], start, end, f[6])
            )
    return cds


def extract_genome_cds(fna_path: str | Path, gff_path: str | Path) -> dict[str, str]:
    """为一个基因组提取全部 CDS 核酸序列。"""
    contigs = load_fasta_simple(fna_path)
    cds_coords = _parse_gff_cds(gff_path)
    out: dict[str, str] = {}
    for locus, segments in cds_coords.items():
        pieces: list[str] = []
        strand = segments[0][3]
        for contig, start, end, seg_strand in segments:
            if contig not in contigs:
                continue
            piece = contigs[contig][start:end]
            if seg_strand == "-":
                piece = reverse_complement(piece)
            pieces.append(piece)
        # 负链多段需按反向顺序拼接；正链按原顺序
        if strand == "-" and len(pieces) > 1:
            pieces = pieces[::-1]
        seq = "".join(pieces).upper()
        if seq:
            out[locus] = seq
    return out


def build_cds_index(genome_dir: str | Path) -> dict[str, str]:
    """遍历基因组目录，合并所有 locus -> CDS 核酸序列。"""
    index: dict[str, str] = {}
    base = Path(genome_dir)
    for sub in sorted(p for p in base.iterdir() if p.is_dir()):
        fna = next(sub.glob("*_genomic.fna*"), None)
        gff = next(sub.glob("*_genomic.gff*"), None)
        if fna is None or gff is None:
            continue
        index.update(extract_genome_cds(fna, gff))
    return index
