#!/usr/bin/env python3
"""探索 BV-BRC E. coli 实验室 AST 数据的分布。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import json
from collections import Counter, defaultdict
from pathlib import Path

RAW = (_ROOT / "data/04_external/bvbrc/ecoli_ast_lab.jsonl")

records = []
with RAW.open() as fh:
    for line in fh:
        records.append(json.loads(line))

print(f"records={len(records)}")
genomes = {r["genome_id"] for r in records}
antibiotics = {r["antibiotic"] for r in records}
print(f"unique genomes={len(genomes)} unique antibiotics={len(antibiotics)}")

pheno = Counter((r.get("resistant_phenotype") or "MISSING") for r in records)
print("phenotype values:", dict(pheno))

std = Counter(r.get("testing_standard") or "NA" for r in records)
print("testing_standard:", dict(std))

# 每抗生素 R/S/I 计数
per_ab = defaultdict(Counter)
for r in records:
    per_ab[r["antibiotic"]][r.get("resistant_phenotype") or "MISSING"] += 1

print("\n=== per-antibiotic counts (sorted by total) ===")
rows = []
for ab, c in per_ab.items():
    rows.append((ab, c.get("Resistant", 0), c.get("Susceptible", 0),
                 c.get("Intermediate", 0), sum(c.values())))

for ab, rr, ss, ii, tot in sorted(rows, key=lambda x: -x[4]):
    print(f"{ab:38s} R={rr:6d} S={ss:6d} I={ii:5d} total={tot:6d}")

# 重复 (genome, antibiotic) 与冲突
pair = defaultdict(list)
for r in records:
    pair[(r["genome_id"], r["antibiotic"])].append(r.get("resistant_phenotype") or "MISSING")
dups = {k: v for k, v in pair.items() if len(v) > 1}
conflicts = {k: v for k, v in dups.items() if len(set(v)) > 1}
print(f"\npairs={len(pair)} duplicated pairs={len(dups)} conflicting pairs={len(conflicts)}")
