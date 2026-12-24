#!/usr/bin/env python3
"""生成肺炎克雷伯菌 PPanGGOLiN fasta 清单（tab：名称, 路径）。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

from pathlib import Path

BASE = _ROOT
FASTA = BASE / "data/07_kpneumoniae/fasta"
OUT = BASE / "data/07_kpneumoniae/kp_fasta_list.tsv"

lines = []
for f in sorted(FASTA.glob("*.fasta")):
    lines.append(f"{f.stem}\t{f}")
OUT.write_text("\n".join(lines) + "\n")
print("wrote", len(lines), "entries ->", OUT)
