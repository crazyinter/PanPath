"""基于真实功能数据库（CARD / VFDB）的层次化多标签构建。

设计要点
--------
1. 两级标签：顶层功能域（AMR / Virulence）+ 机制/功能细类，
   每个正标签都可溯源到具体的 ARO  accession 或 VFG 条目。
2. 同源赋值：CARD 走蛋白-蛋白 MMseqs2，VFDB（MetaVF 扩展集）走核酸-核酸
   MMseqs2，命中后经各自索引表映射到受控标签，避免 product 文本匹配的歧义。
3. 本模块只做解析、比对与映射，不绑定具体目录；25 株验证通过后可直接复用到
   308 株大图，节点顺序由调用方传入。
"""
from __future__ import annotations

import gzip
import os
import shutil
import subprocess
from dataclasses import dataclass, field
from pathlib import Path

# ---------------------------------------------------------------------------
# 标签体系
# ---------------------------------------------------------------------------
DOMAIN_LABELS = ["AMR", "Virulence"]

AMR_MECHANISM_LABELS = [
    "AMR_inactivation",
    "AMR_target_alteration",
    "AMR_efflux",
    "AMR_target_protection",
    "AMR_target_replacement",
    "AMR_reduced_permeability",
]

VF_CATEGORY_LABELS = [
    "VF_secretory",
    "VF_true",
    "VF_housekeeping",
    "VF_colonization",
    "VF_immune_evasion",
    "VF_regulatory",
    "VF_processing",
]

LABEL_NAMES = DOMAIN_LABELS + AMR_MECHANISM_LABELS + VF_CATEGORY_LABELS

# CARD Resistance Mechanism 原文 -> 受控标签
_CARD_MECHANISM_MAP = {
    "antibiotic inactivation": "AMR_inactivation",
    "antibiotic target alteration": "AMR_target_alteration",
    "antibiotic efflux": "AMR_efflux",
    "antibiotic target protection": "AMR_target_protection",
    "antibiotic target replacement": "AMR_target_replacement",
    "reduced permeability to antibiotic": "AMR_reduced_permeability",
    # 以下为表型层面的描述，不是可直接注释的基因功能，不纳入标签
    "resistance by absence": None,
    "resistance by host-dependent nutrient acquisition": None,
}

# VFDB category 原文 -> 受控标签
_VF_CATEGORY_MAP = {
    "Secretory_VF": "VF_secretory",
    "True_VF": "VF_true",
    "Housekeeping_VF": "VF_housekeeping",
    "Colonization_VF": "VF_colonization",
    "Immune_evasion_VF": "VF_immune_evasion",
    "Regulatory_VF": "VF_regulatory",
    "Processing_VF": "VF_processing",
    "NA": None,
}


# ---------------------------------------------------------------------------
# 通用 FASTA 解析
# ---------------------------------------------------------------------------
def _open_text(path: str | Path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "rt")


def parse_fasta(path: str | Path) -> dict[str, str]:
    """读取 FASTA（可 gzip），返回 {header 首个 token: 序列}。"""
    records: dict[str, str] = {}
    current = None
    parts: list[str] = []
    with _open_text(path) as fh:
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


def parse_fasta_full_header(path: str | Path) -> dict[str, tuple[str, str]]:
    """返回 {header 首个 token: (完整 header 描述, 序列)}，保留基因名等注释。"""
    records: dict[str, tuple[str, str]] = {}
    current = None
    header_text = ""
    parts: list[str] = []
    with _open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith(">"):
                if current is not None:
                    records[current] = (header_text, "".join(parts))
                header_text = line[1:]
                current = header_text.split()[0]
                parts = []
            else:
                parts.append(line)
    if current is not None:
        records[current] = (header_text, "".join(parts))
    return records


def write_fasta(path: str | Path, records: dict[str, str]) -> None:
    """写 FASTA，序列按 80 列换行。"""
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "wt") as fh:
        for rid, seq in records.items():
            fh.write(f">{rid}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i : i + 80] + "\n")


# ---------------------------------------------------------------------------
# CARD 解析
# ---------------------------------------------------------------------------
@dataclass
class AROEntry:
    aro: str
    name: str = ""
    gene_family: str = ""
    mechanisms: list[str] = field(default_factory=list)
    drug_classes: list[str] = field(default_factory=list)


def card_aro_from_header(record_id: str) -> str:
    """`gb|ACT97415.1|ARO:3002999|CblA-1` -> `ARO:3002999`。"""
    for token in record_id.split("|"):
        if token.startswith("ARO:"):
            return token
    return ""


def load_card_proteins(card_dir: str | Path) -> dict[str, str]:
    """合并 CARD 全部蛋白模型 FASTA（homolog/variant/overexpression/knockout）。"""
    card_dir = Path(card_dir)
    merged: dict[str, str] = {}
    for fasta in sorted(card_dir.glob("protein_fasta_*.fasta")):
        merged.update(parse_fasta(fasta))
    return merged


def load_aro_index(card_dir: str | Path) -> dict[str, AROEntry]:
    """读取 aro_index.tsv，建立 ARO -> 机制/药物/家族条目。"""
    path = Path(card_dir) / "aro_index.tsv"
    entries: dict[str, AROEntry] = {}
    with open(path, "rt", errors="ignore") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(header):
                continue
            aro = f[idx["ARO Accession"]]
            mech_raw = f[idx["Resistance Mechanism"]]
            mechanisms = [m.strip() for m in mech_raw.split(";") if m.strip()]
            drugs = [d.strip() for d in f[idx["Drug Class"]].split(";") if d.strip()]
            entries[aro] = AROEntry(
                aro=aro,
                name=f[idx["ARO Name"]],
                gene_family=f[idx["AMR Gene Family"]],
                mechanisms=mechanisms,
                drug_classes=drugs,
            )
    return entries


def load_protein_to_aro(card_dir: str | Path) -> dict[str, str]:
    """建立蛋白 accession -> ARO 映射。

    MMseqs2 createdb 会把 CARD 的 NCBI 风格 header 规范化为蛋白 accession
    （如 BAA07390.1），m8 里的 target 不再含 ARO: 前缀，需经此映射回到 ARO。
    """
    path = Path(card_dir) / "aro_index.tsv"
    prot2aro: dict[str, str] = {}
    with open(path, "rt", errors="ignore") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(header):
                continue
            prot = f[idx["Protein Accession"]]
            if prot:
                prot2aro[prot] = f[idx["ARO Accession"]]
    return prot2aro


def map_aro_to_labels(aro: AROEntry) -> set[str]:
    """把一个 ARO 条目的复合机制映射到受控标签（含域标签 AMR）。"""
    labels = {"AMR"}
    for mech in aro.mechanisms:
        target = _CARD_MECHANISM_MAP.get(mech)
        if target:
            labels.add(target)
    return labels


# ---------------------------------------------------------------------------
# MetaVF / VFDB 解析
# ---------------------------------------------------------------------------
@dataclass
class VFEntry:
    vfg: str
    vf_name: str = ""
    category: str = ""
    prophage: bool = False
    plasmid: bool = False
    host_species: str = ""


def vfg_from_header(record_id: str) -> str:
    """`VFG042219|NZ_CP035753.1|8669-9217` -> `VFG042219`。"""
    return record_id.split("|")[0]


def load_vf_index(vf_info_path: str | Path) -> dict[str, VFEntry]:
    """读取 VF_info_file，建立 VFG -> 类别/元件标记。"""
    entries: dict[str, VFEntry] = {}
    with open(vf_info_path, "rt", errors="ignore") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(header):
                continue
            vfg = f[idx["VFid"]]
            entries[vfg] = VFEntry(
                vfg=vfg,
                vf_name=f[idx["VF"]],
                category=f[idx["category"]],
                prophage=f[idx["prophage"]] == "Y",
                plasmid=f[idx["plasmid"]] == "Y",
                host_species=f[idx["Host_species"]],
            )
    return entries


def map_vf_to_labels(vf: VFEntry) -> set[str]:
    """把 VFDB category 映射到受控标签（含域标签 Virulence）。"""
    labels = {"Virulence"}
    target = _VF_CATEGORY_MAP.get(vf.category)
    if target:
        labels.add(target)
    return labels


# ---------------------------------------------------------------------------
# MMseqs2 比对
# ---------------------------------------------------------------------------
@dataclass
class Hit:
    query: str
    target: str
    pident: float
    alnlen: int
    qcov: float
    tcov: float
    evalue: float
    bitscore: float


_M8_FIELDS = "query,target,pident,alnlen,qstart,qend,tstart,tend,evalue,bits,qcov,tcov"


def run_mmseqs(
    query_fasta: str | Path,
    target_fasta: str | Path,
    work_dir: str | Path,
    mmseqs_bin: str,
    sensitivity: float = 7.5,
    threads: int = 8,
    search_type: int | None = None,
) -> str:
    """运行 createdb -> search -> convertalis，返回 m8 结果路径。

    临时数据库放在 work_dir（建议 WSL 本地 /tmp，避免 drvfs 兼容问题），
    输出 m8 由调用方决定是否落在 G 盘。

    search_type：蛋白搜索留空（自动）；核酸-核酸搜索传 3，
    否则 MMseqs 无法判断应做核酸还是翻译搜索。
    """
    work_dir = Path(work_dir)
    # 清空专用工作目录，避免上一次失败残留的 aln/dbtype 导致重跑冲突
    if work_dir.exists():
        shutil.rmtree(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    qdb = work_dir / "query_db"
    tdb = work_dir / "target_db"
    aln = work_dir / "aln"
    m8 = work_dir / "hits.m8"

    def _run(args: list[str]) -> None:
        proc = subprocess.run(
            [mmseqs_bin] + args, capture_output=True, text=True
        )
        if proc.returncode != 0:
            raise RuntimeError(
                f"MMseqs2 失败: {' '.join(args)}\n{proc.stderr[:800]}"
            )

    _run(["createdb", str(query_fasta), str(qdb)])
    _run(["createdb", str(target_fasta), str(tdb)])
    search_args = [
        "search", str(qdb), str(tdb), str(aln), str(work_dir / "tmp"),
        "-s", str(sensitivity), "--threads", str(threads),
    ]
    if search_type is not None:
        search_args += ["--search-type", str(search_type)]
    _run(search_args)
    _run(
        [
            "convertalis", str(qdb), str(tdb), str(aln), str(m8),
            "--format-output", _M8_FIELDS, "--threads", str(threads),
        ]
    )
    return str(m8)


def parse_m8(m8_path: str | Path) -> dict[str, list[Hit]]:
    """解析 m8，按 query 聚合命中（m8 已按 bitscore 降序）。"""
    out: dict[str, list[Hit]] = {}
    with open(m8_path, "rt", errors="ignore") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            hit = Hit(
                query=f[0],
                target=f[1],
                pident=float(f[2]),
                alnlen=int(f[3]),
                evalue=float(f[8]),
                bitscore=float(f[9]),
                qcov=float(f[10]),
                tcov=float(f[11]),
            )
            out.setdefault(hit.query, []).append(hit)
    return out


def filter_hits(
    hits: list[Hit],
    min_ident: float,
    min_qcov: float,
    max_evalue: float,
) -> list[Hit]:
    """按身份/覆盖度/期望值阈值过滤同源命中。"""
    return [
        h
        for h in hits
        if h.pident >= min_ident
        and h.qcov >= min_qcov
        and h.evalue <= max_evalue
    ]
