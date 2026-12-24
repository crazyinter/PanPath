#!/usr/bin/env python3
"""分析带 AST 菌株的 accession 构成与序列获取可行性。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
import json
from collections import Counter
from pathlib import Path

DIR = (_ROOT / "data/04_external/bvbrc")

# 表型矩阵里的 genome
with (DIR / "phenotype_matrix.csv").open() as fh:
    reader = csv.reader(fh)
    header = next(reader)
    ast_genomes = {row[0] for row in reader}
print(f"genomes in phenotype matrix={len(ast_genomes)}")

acc = {}
with (DIR / "ecoli_genome_accessions.jsonl").open() as fh:
    for line in fh:
        r = json.loads(line)
        acc[r["genome_id"]] = r

covered = ast_genomes & set(acc)
print(f"matched in accession map={len(covered)}")

has_sra = 0
has_gb = 0
prefix = Counter()
status = Counter()
for gid in covered:
    r = acc[gid]
    sra = (r.get("sra_accession") or "").strip()
    gb = (r.get("genbank_accessions") or "").strip()
    if sra:
        has_sra += 1
        prefix[sra[:3]] += 1
    if gb:
        has_gb += 1
    status[r.get("genome_status") or "NA"] += 1

print(f"has sra_accession={has_sra}")
print(f"has genbank_accessions={has_gb}")
print("sra prefixes:", dict(prefix))
print("genome status:", dict(status))

# 看几条样例
print("\n=== samples ===")
for gid in list(covered)[:5]:
    r = acc[gid]
    print(gid, "| sra:", r.get("sra_accession"), "| biosample:", r.get("biosample_accession"),
          "| gb:", r.get("genbank_accessions"), "| status:", r.get("genome_status"))
