#!/usr/bin/env python3
"""构建 pilot 外部 AST 队列：6 个核心抗生素，R/S 均衡，确保可下载。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
import json
import random
from collections import defaultdict
from pathlib import Path

DIR = (_ROOT / "data/04_external/bvbrc")
SEED = 20261218
PER_CLASS = 40
ANTIBIOTICS = [
    "ciprofloxacin",
    "ceftazidime",
    "gentamicin",
    "ampicillin",
    "trimethoprim/sulfamethoxazole",
    "meropenem",
]

# 可下载的 genome（accession map 里有 sra 或 gb）
downloadable = set()
with (DIR / "ecoli_genome_accessions.jsonl").open() as fh:
    for line in fh:
        r = json.loads(line)
        if (r.get("sra_accession") or "").strip() or (r.get("genbank_accessions") or "").strip():
            downloadable.add(r["genome_id"])

# 收集每抗生素 R/S 菌株
by_ab = {ab: {"R": [], "S": []} for ab in ANTIBIOTICS}
all_labels = defaultdict(dict)
with (DIR / "cleaned_pairs.csv").open() as fh:
    for row in csv.DictReader(fh):
        ab = row["antibiotic"]
        gid = row["genome_id"]
        if ab in ANTIBIOTICS and gid in downloadable:
            by_ab[ab][row["label"]].append(gid)
            all_labels[gid][ab] = row["label"]

rng = random.Random(SEED)
selected = set()
for ab in ANTIBIOTICS:
    for label in ("R", "S"):
        pool = sorted(by_ab[ab][label])
        rng.shuffle(pool)
        chosen = pool[:PER_CLASS]
        selected.update(chosen)
        print(f"{ab:35s} {label}: pool={len(pool)} chosen={len(chosen)}")

selected = sorted(selected)
print(f"\nunique pilot genomes={len(selected)}")

# 写清单
out = DIR / "pilot_cohort.csv"
with out.open("w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["genome_id"] + ANTIBIOTICS)
    for gid in selected:
        row = [gid]
        for ab in ANTIBIOTICS:
            row.append(all_labels[gid].get(ab, ""))
        w.writerow(row)
print(f"wrote {out}")

# 标签分布概览
for ab in ANTIBIOTICS:
    present = [g for g in selected if ab in all_labels[g]]
    rr = sum(1 for g in present if all_labels[g][ab] == "R")
    print(f"  {ab:35s} covered={len(present):4d} R={rr:3d} S={len(present)-rr:3d}")
