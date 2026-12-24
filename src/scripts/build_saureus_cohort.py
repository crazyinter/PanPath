#!/usr/bin/env python3
"""构建金黄色葡萄球菌跨物种队列：从 100k raw AST 聚合 R/S，选 400 株。

8 个抗生素覆盖金葡主要药物类别与耐药机制；在至少 6 个药物上有明确
二分类标签的菌株进入候选，再用固定随机种子抽取 400 株，输出 phenotype
矩阵与队列清单。
"""
import csv
import json
import random
from collections import defaultdict
from pathlib import Path

BASE = Path(r"G:\DoubaoData\chats\2026-12-17\PanPath")
OUT = BASE / "data/08_saureus"
RAW = OUT / "bvbrc/saureus_ast_raw.jsonl"

TARGET = ["penicillin", "methicillin", "ciprofloxacin", "erythromycin",
          "clindamycin", "gentamicin", "tetracycline",
          "trimethoprim/sulfamethoxazole"]
LIMIT = 400
MIN_LABELS = 6
SEED = 20261223

rec = defaultdict(dict)
for line in open(RAW, encoding="utf-8"):
    r = json.loads(line)
    ab, ph, gid = r.get("antibiotic"), r.get("resistant_phenotype"), r.get("genome_id")
    if ab in TARGET and ph in ("Susceptible", "Resistant"):
        rec[gid][ab] = "1" if ph == "Resistant" else "0"

eligible = [g for g, d in rec.items()
            if sum(1 for ab in TARGET if ab in d) >= MIN_LABELS]
print(f"候选菌株（>= {MIN_LABELS} 标签）: {len(eligible)}")

rng = random.Random(SEED)
eligible_sorted = sorted(eligible)
rng.shuffle(eligible_sorted)
selected = sorted(eligible_sorted[:LIMIT])
print(f"选定队列: {len(selected)}")

with open(OUT / "sa_phenotype_matrix.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["genome_id"] + TARGET)
    for gid in selected:
        w.writerow([gid] + [rec[gid].get(ab, "") for ab in TARGET])

with open(OUT / "sa_cohort.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["genome_id"])
    for gid in selected:
        w.writerow([gid])

print("\n各药物标签分布：")
for ab in TARGET:
    vals = [rec[g].get(ab) for g in selected]
    nR, nS = vals.count("1"), vals.count("0")
    print(f"  {ab:32s} R={nR:4d} S={nS:4d} missing={len(vals)-nR-nS}")
