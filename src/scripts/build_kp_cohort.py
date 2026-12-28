#!/usr/bin/env python3
"""构建肺炎克雷伯菌第二物种队列：从 raw AST 聚合 R/S，选代表性子集。

选 10 个与大肠杆菌重叠的主流抗生素，保留在至少 6 个上有明确 R/S 的菌株，
取前 400 株，输出 phenotype 矩阵与队列清单。
"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
import json
from collections import defaultdict
from pathlib import Path

BASE = _ROOT
OUT = BASE / "data/07_kpneumoniae"
RAW = OUT / "kp_ast_raw.jsonl"

TARGET = ["ciprofloxacin", "gentamicin", "meropenem", "cefepime", "ceftazidime",
          "amikacin", "trimethoprim/sulfamethoxazole", "ertapenem",
          "piperacillin/tazobactam", "levofloxacin"]
LIMIT = 400
MIN_LABELS = 6

# genome -> antibiotic -> R/S
rec = defaultdict(dict)
for line in open(RAW):
    r = json.loads(line)
    ab, ph, gid = r.get("antibiotic"), r.get("resistant_phenotype"), r.get("genome_id")
    if ab in TARGET and ph in ("Susceptible", "Resistant"):
        rec[gid][ab] = "1" if ph == "Resistant" else "0"

eligible = []
for gid, labels in rec.items():
    if len(labels) >= MIN_LABELS:
        eligible.append(gid)
eligible.sort()
selected = eligible[:LIMIT]
print(f"eligible genomes={len(eligible)}, selected={len(selected)}")

# phenotype 矩阵（缺失留空）
with open(OUT / "kp_phenotype_matrix.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["genome_id"] + TARGET)
    for gid in selected:
        w.writerow([gid] + [rec[gid].get(ab, "") for ab in TARGET])

with open(OUT / "kp_cohort.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["genome_id"])
    for gid in selected:
        w.writerow([gid])

# 标签分布
for ab in TARGET:
    vals = [rec[g].get(ab) for g in selected]
    nR = vals.count("1"); nS = vals.count("0")
    print(f"  {ab:32s} R={nR:4d} S={nS:4d} missing={len(vals)-nR-nS}")
