"""一次性缓存：anchor_mapping 解析为 WSL 本地 pickle，供路径 B 快速加载。

输出至 PANPATH_WORK 下 panpath_anchor/pathB_cache/
  genome_nodes.pkl  {genome: sorted[node,...]}
  locus_genome.pkl  {locus: genome}
"""
from __future__ import annotations
# --- portable work root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable work root ---

import csv
import gzip
import pickle
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ANCHOR = ROOT / "data/03_processed/anchor_308"
OUT = (_WORK / "panpath_anchor/pathB_cache")
OUT.mkdir(parents=True, exist_ok=True)

genome_nodes: dict[str, set] = {}
locus_genome: dict[str, str] = {}
with gzip.open(ANCHOR / "anchor_mapping.csv.gz", "rt") as fh:
    for row in csv.DictReader(fh):
        n = int(row["node"])
        genome_nodes.setdefault(row["genome"], set()).add(n)
        locus_genome[row["locus"]] = row["genome"]

genome_nodes = {g: sorted(v) for g, v in genome_nodes.items()}
with open(OUT / "genome_nodes.pkl", "wb") as fh:
    pickle.dump(genome_nodes, fh)
with open(OUT / "locus_genome.pkl", "wb") as fh:
    pickle.dump(locus_genome, fh)

print(f"genomes {len(genome_nodes)}; locus {len(locus_genome)}; -> {OUT}")
