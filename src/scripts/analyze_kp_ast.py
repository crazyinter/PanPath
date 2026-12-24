#!/usr/bin/env python3
"""分析已拉取的肺炎克雷伯菌 AST：覆盖菌株数、抗生素数与标签分布。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import collections
import json

PATH = str(_ROOT / "data/07_kpneumoniae/kp_ast_raw.jsonl")

gids = set()
ab_counter = collections.Counter()
phen_counter = collections.Counter()
n = 0
for line in open(PATH):
    r = json.loads(line)
    gids.add(r["genome_id"])
    ab_counter[r.get("antibiotic", "?")] += 1
    phen_counter[r.get("resistant_phenotype", "?")] += 1
    n += 1

print("records", n)
print("distinct genomes", len(gids))
print("distinct antibiotics", len(ab_counter))
print("phenotypes", dict(phen_counter))
print("\ntop antibiotics:")
for ab, c in ab_counter.most_common(15):
    print(f"  {ab:35s} {c}")
