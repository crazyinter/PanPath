#!/usr/bin/env python3
"""生成金黄色葡萄球菌 PPanGGOLiN fasta 清单（两列 TSV：名称、路径）。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
from pathlib import Path

from _paths import ROOT as BASE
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
        # PPanGGOLiN 在 WSL 内运行；_ROOT 需为 WSL 可访问的仓库路径（如挂载盘下的路径）
        w.writerow([gid, f"{_ROOT}/data/08_saureus/fasta/{gid}.fasta"])

print(f"写入 {len(gids)-len(missing)} 条清单 -> {OUT}")
if missing:
    print("缺失/过小:", missing)
