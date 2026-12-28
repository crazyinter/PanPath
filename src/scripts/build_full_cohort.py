#!/usr/bin/env python3
"""从 phenotype_matrix 构建全量队列清单，统计 33 抗生素标签分布。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
from pathlib import Path

import numpy as np

G = _ROOT
src = G / "data/04_external/bvbrc/phenotype_matrix.csv"

with open(src) as fh:
    reader = csv.DictReader(fh)
    antibiotics = [c for c in reader.fieldnames if c != "genome_id"]
    rows = list(reader)

print(f"genomes in matrix: {len(rows)}")
print(f"antibiotics: {len(antibiotics)}")

# 每株有效标签数
cohort = []
for r in rows:
    valid = sum(1 for ab in antibiotics if r[ab].strip() in ("0", "1"))
    if valid >= 1:
        cohort.append((r["genome_id"], valid))

with open(G / "data/04_external/bvbrc/full_cohort.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["genome_id", "n_labeled_antibiotics"])
    w.writerows(cohort)

print(f"full cohort (>=1 label): {len(cohort)}")
vl = np.array([v for _, v in cohort])
print(f"labels/genome: median={np.median(vl):.0f} mean={vl.mean():.1f} max={vl.max()}")

# 33 抗生素全量 R/S 分布
print("\nR/S counts across full cohort:")
summary = []
for ab in antibiotics:
    r = sum(1 for r0 in rows if r0[ab].strip() == "1")
    s = sum(1 for r0 in rows if r0[ab].strip() == "0")
    summary.append((ab, r, s))
for ab, r, s in summary:
    flag = "OK" if r >= 100 and s >= 100 else "small"
    print(f"  {ab:38s} R={r:5d} S={s:5d} {flag}")
