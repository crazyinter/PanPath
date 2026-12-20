#!/usr/bin/env python3
"""生成肺炎克雷伯菌 PPanGGOLiN fasta 清单（tab：名称, 路径）。"""
from pathlib import Path

BASE = Path("/mnt/g/DoubaoData/chats/2026-12-17/PanPath")
FASTA = BASE / "data/07_kpneumoniae/fasta"
OUT = BASE / "data/07_kpneumoniae/kp_fasta_list.tsv"

lines = []
for f in sorted(FASTA.glob("*.fasta")):
    lines.append(f"{f.stem}\t{f}")
OUT.write_text("\n".join(lines) + "\n")
print("wrote", len(lines), "entries ->", OUT)
