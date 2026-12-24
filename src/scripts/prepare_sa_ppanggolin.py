#!/usr/bin/env python3
"""生成金黄色葡萄球菌 PPanGGOLiN fasta 清单（两列 TSV：名称、路径）。"""
import csv
from pathlib import Path

BASE = Path(r"G:\DoubaoData\chats\2026-12-17\PanPath")
FASTA = BASE / "data/08_saureus/fasta"
OUT = BASE / "data/08_saureus/sa_fasta_list.tsv"

with open(BASE / "data/08_saureus/sa_cohort.csv", newline="", encoding="utf-8") as fh:
    gids = [r["genome_id"] for r in csv.DictReader(fh)]

missing = []
with open(OUT, "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh, delimiter="\t")
    for gid in gids:
        p = FASTA / f"{gid}.fasta"
        if not p.exists() or p.stat().st_size < 100000:
            missing.append(gid)
            continue
        # PPanGGOLiN 在 WSL 内运行，使用 /mnt/g 路径
        w.writerow([gid, f"/mnt/g/DoubaoData/chats/2026-12-17/PanPath/data/08_saureus/fasta/{gid}.fasta"])

print(f"写入 {len(gids)-len(missing)} 条清单 -> {OUT}")
if missing:
    print("缺失/过小:", missing)
