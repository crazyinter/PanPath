"""蛋白序列读取：解析各基因组 protein.faa.gz，建立 RefSeq 蛋白 id 到序列的索引。"""
from __future__ import annotations

import gzip
from pathlib import Path


def parse_fasta(faa_path: str | Path) -> dict[str, str]:
    """解析单个（可 gzip 压缩的）蛋白 FASTA，返回 {蛋白id: 序列}。

    只取 header 第一个空白前的 token 作为 id（如 WP_000002283.1）。
    """
    opener = gzip.open if str(faa_path).endswith(".gz") else open
    records: dict[str, str] = {}
    current_id: str | None = None
    seq_parts: list[str] = []
    with opener(faa_path, "rt", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_id is not None:
                    records[current_id] = "".join(seq_parts)
                current_id = line[1:].split()[0]
                seq_parts = []
            else:
                seq_parts.append(line)
    if current_id is not None:
        records[current_id] = "".join(seq_parts)
    return records


def build_protein_index(genome_dir: str | Path) -> dict[str, str]:
    """遍历基因组目录下所有 protein.faa.gz，合并为全局蛋白序列索引。"""
    index: dict[str, str] = {}
    genome_path = Path(genome_dir)
    for faa in sorted(genome_path.glob("**/*_protein.faa.gz")):
        index.update(parse_fasta(faa))
    return index
