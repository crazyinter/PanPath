"""从 NCBI Assembly 采集扩大的大肠杆菌完整基因组清单（RefSeq，带注释）。

通过 E-utilities esearch + esummary 获取元数据，筛选 GCF、完整基因组、
含 RefSeq FTP 路径的条目，排除已有 25 株，目标选出约 320 株，输出下载清单。

用法（WSL panpath-ml）：python src/scripts/fetch_assembly_list.py
"""
from __future__ import annotations

import csv
import json
import re
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
TARGET = 320
FETCH_IDS = 2000

TERM = (
    'Escherichia coli[Organism] AND "complete genome"[Assembly Level] '
    "AND latest[filter]"
)
BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"


def get_json(url: str) -> dict:
    with urllib.request.urlopen(url, timeout=60) as resp:
        return json.loads(resp.read().decode())


def esearch() -> list[str]:
    query = urllib.parse.urlencode({
        "db": "assembly", "term": TERM,
        "retmax": FETCH_IDS, "retmode": "json",
    })
    return get_json(BASE + "esearch.fcgi?" + query)["esearchresult"]["idlist"]


def esummary(ids: list[str]) -> list[dict]:
    rows = []
    for b in range(0, len(ids), 200):
        query = urllib.parse.urlencode({
            "db": "assembly",
            "id": ",".join(ids[b : b + 200]),
            "retmode": "json",
        })
        result = get_json(BASE + "esummary.fcgi?" + query)["result"]
        rows.extend(result[aid] for aid in result["uids"])
        time.sleep(0.4)
    return rows


def meta_value(meta: str, category: str) -> str:
    m = re.search(
        rf'category="{category}"[^>]*>(\d+)<', meta
    )
    return m.group(1) if m else ""


def main() -> None:
    existing = set()
    with open(
        PROJECT_ROOT / "data/03_processed/selected_genomes.csv",
        encoding="utf-8",
    ) as fh:
        for row in csv.DictReader(fh):
            existing.add(row["accession"])

    ids = esearch()
    print(f"esearch 取回 {len(ids)} 个 id；esummary 获取元数据 ...")
    meta = esummary(ids)

    chosen, seen_ftp = [], set()
    for m in meta:
        acc = m.get("assemblyaccession", "")
        ftp = m.get("ftppath_refseq", "")
        props = m.get("propertylist", [])
        if not acc.startswith("GCF"):
            continue
        if not ftp or ftp in seen_ftp or acc in existing:
            continue
        if "full-genome-representation" not in props:
            continue
        seen_ftp.add(ftp)
        stats = m.get("meta", "")
        chosen.append({
            "uid": m.get("uid", ""),
            "accession": acc,
            "name": m.get("assemblyname", ""),
            "contigs": meta_value(stats, "contig_count"),
            "total_length": meta_value(stats, "total_length"),
            "ftp": ftp,
        })
        if len(chosen) >= TARGET:
            break

    out = PROJECT_ROOT / "data/03_processed/expanded_genomes.csv"
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(chosen[0].keys()))
        w.writeheader()
        w.writerows(chosen)
    print(f"选定 {len(chosen)} 株；清单已保存 {out}")


if __name__ == "__main__":
    main()
