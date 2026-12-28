#!/usr/bin/env python3
"""诊断 (genome,antibiotic) 冲突构成，区分 MISSING 参与与真实 R/S 硬冲突。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[3])
# --- end portable project root ---

import json
from collections import Counter, defaultdict
from pathlib import Path

RAW = (_ROOT / "data/04_external/bvbrc/ecoli_ast_lab.jsonl")
pair = defaultdict(list)
with RAW.open() as fh:
    for line in fh:
        r = json.loads(line)
        p = r.get("resistant_phenotype") or "MISSING"
        pair[(r["genome_id"], r["antibiotic"])].append((p, r.get("testing_standard") or "NA"))

valid = {"Resistant", "Susceptible", "Intermediate", "Susceptible-dose dependent"}
hard_conflict = []
missing_resolved = 0
clean_dup = 0
for k, vals in pair.items():
    labels = [v[0] for v in vals]
    distinct = set(labels)
    if len(distinct) <= 1:
        if len(labels) > 1:
            clean_dup += 1
        continue
    non_missing = distinct - {"MISSING"}
    if len(non_missing) <= 1:
        missing_resolved += 1  # MISSING 与单一有效标签共存
        continue
    hard_conflict.append((k, vals))

print(f"total pairs={len(pair)}")
print(f"pure duplicates (single label, n>1)={clean_dup}")
print(f"conflicts resolved by dropping MISSING={missing_resolved}")
print(f"HARD conflicts (>=2 distinct valid labels)={len(hard_conflict)}")

print("\n=== sample hard conflicts ===")
for k, vals in hard_conflict[:15]:
    print(k, vals)

# 硬冲突里 R vs S 直接对立的有多少
rs = 0
for k, vals in hard_conflict:
    s = {v[0] for v in vals}
    if "Resistant" in s and "Susceptible" in s:
        rs += 1
print(f"\nhard conflicts containing both R and S = {rs}")
