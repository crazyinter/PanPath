#!/usr/bin/env python3
"""清洗 BV-BRC E. coli 实验室 AST，构建 genome x antibiotic 二分类表型矩阵。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
import json
from collections import defaultdict
from pathlib import Path

RAW = (_ROOT / "data/04_external/bvbrc/ecoli_ast_lab.jsonl")
OUTDIR = (_ROOT / "data/04_external/bvbrc")

# 仅保留干净的 R / S 二分类
KEEP = {"Resistant": "R", "Susceptible": "S"}


def norm_std(s):
    s = (s or "").strip().upper()
    if "CLSI" in s and "EUCAST" in s:
        return "BOTH"
    if "CLSI" in s:
        return "CLSI"
    if "EUCAST" in s:
        return "EUCAST"
    return "NA"


pair = defaultdict(list)
n_missing = 0
n_intermediate = 0
with RAW.open() as fh:
    for line in fh:
        r = json.loads(line)
        raw_p = r.get("resistant_phenotype")
        if not raw_p:
            n_missing += 1
            continue
        if raw_p not in KEEP:
            n_intermediate += 1
            continue
        pair[(r["genome_id"], r["antibiotic"])].append(
            (KEEP[raw_p], norm_std(r.get("testing_standard")))
        )

cleaned = {}
hard_conflict = 0
for (gid, ab), vals in pair.items():
    labels = {p for p, _ in vals}
    if len(labels) > 1:
        hard_conflict += 1
        continue  # 跳过 R vs S 硬冲突
    label = next(iter(labels))
    standards = sorted({s for _, s in vals if s != "NA"})
    std = standards[0] if standards else "NA"
    cleaned[(gid, ab)] = (label, std)

print(f"dropped missing={n_missing} intermediate/other={n_intermediate}")
print(f"hard conflicts skipped={hard_conflict}")
print(f"cleaned pairs={len(cleaned)}")

# 每抗生素 R/S 统计
per_ab = defaultdict(lambda: [0, 0])
genomes = set()
for (gid, ab), (label, _) in cleaned.items():
    genomes.add(gid)
    if label == "R":
        per_ab[ab][0] += 1
    else:
        per_ab[ab][1] += 1

# 选 R>=100 且 S>=100 的抗生素
selected = sorted(
    [ab for ab, (rr, ss) in per_ab.items() if rr >= 100 and ss >= 100],
    key=lambda x: -(per_ab[x][0] + per_ab[x][1]),
)
print(f"genomes with >=1 clean label={len(genomes)}")
print(f"selected antibiotics (R>=100,S>=100)={len(selected)}")
for ab in selected:
    rr, ss = per_ab[ab]
    print(f"  {ab:35s} R={rr:5d} S={ss:5d}")

# 写长表
with (OUTDIR / "cleaned_pairs.csv").open("w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["genome_id", "antibiotic", "label", "standard"])
    for (gid, ab), (label, std) in sorted(cleaned.items()):
        w.writerow([gid, ab, label, std])

# 写抗生素统计
with (OUTDIR / "antibiotic_summary.csv").open("w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["antibiotic", "resistant", "susceptible", "selected"])
    for ab in sorted(per_ab, key=lambda x: -(per_ab[x][0] + per_ab[x][1])):
        rr, ss = per_ab[ab]
        w.writerow([ab, rr, ss, int(ab in selected)])

# 写表型矩阵（仅选中抗生素；1=R 0=S 空=NA）
sel_genomes = sorted({gid for (gid, ab) in cleaned if ab in selected})
with (OUTDIR / "phenotype_matrix.csv").open("w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["genome_id"] + selected)
    for gid in sel_genomes:
        row = [gid]
        for ab in selected:
            if (gid, ab) in cleaned:
                row.append(1 if cleaned[(gid, ab)][0] == "R" else 0)
            else:
                row.append("")
        w.writerow(row)

with (OUTDIR / "selected_antibiotics.json").open("w") as fh:
    json.dump(selected, fh, indent=2)

print(f"\nwrote cleaned_pairs.csv, antibiotic_summary.csv, phenotype_matrix.csv, selected_antibiotics.json")
print(f"matrix genomes={len(sel_genomes)} antibiotics={len(selected)}")
