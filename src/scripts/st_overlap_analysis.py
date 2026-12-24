#!/usr/bin/env python3
"""WP14 外部队列 ST 重叠排查与物种构成分析。

1) 解析 Liverpool 762 株的 mlst 分型（物种 scheme + ST）；
2) 解析 BV-BRC 9412 训练队列的 MLST；
3) 量化两者的 ST 交集，区分"同 ST（克隆背景在训练中出现过）"与"新 ST"；
4) 输出物种构成与分层映射，供外部验证按物种、按 ST 重新分层评估。
"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
import json
import re
from collections import Counter
from pathlib import Path

import numpy as np

BASE = _ROOT
OUT = BASE / "data/05_results/wp14_st"
OUT.mkdir(parents=True, exist_ok=True)

# ---------- Liverpool mlst（强制 ecoli scheme，官方 Tax ID 均为 562） ----------
liv = {}
with open(OUT / "liverpool_mlst_ecoli.tsv") as fh:
    for line in fh:
        parts = line.rstrip("\n").split("\t")
        fp, scheme, st = parts[0], parts[1], parts[2]
        gid = re.sub(r"\.fna$", "", Path(fp).name)
        liv[gid] = {"scheme": scheme, "st": st}

# ---------- BV-BRC training ST ----------
bvbrc_st = {}
with open(BASE / "data/04_external/bvbrc/full_mlst.csv") as fh:
    for r in csv.DictReader(fh):
        bvbrc_st[r["genome_id"]] = r["st"].strip()

train_st_set = {s for s in bvbrc_st.values() if s not in ("", "NA")}

# ---------- ST 交集（全部为大肠杆菌） ----------
ecoli_known = {g: v for g, v in liv.items() if v["st"] != "-"}
ecoli_unknown = {g: v for g, v in liv.items() if v["st"] == "-"}

ecoli_st_counter = Counter(v["st"] for v in ecoli_known.values())
overlap_sts = {s for s in ecoli_st_counter if s in train_st_set}
novel_sts = {s for s in ecoli_st_counter if s not in train_st_set}

same_st_genomes = [g for g, v in ecoli_known.items() if v["st"] in overlap_sts]
novel_st_genomes = [g for g, v in ecoli_known.items() if v["st"] in novel_sts]

summary = {
    "n_liverpool": len(liv),
    "organism": "Escherichia coli (all 762, Tax ID 562 per accession_mapping)",
    "n_known_st": len(ecoli_known),
    "n_unknown_st": len(ecoli_unknown),
    "n_distinct_st": len(ecoli_st_counter),
    "n_training_st": len(train_st_set),
    "n_overlap_st": len(overlap_sts),
    "n_novel_st": len(novel_sts),
    "n_same_st_as_training": len(same_st_genomes),
    "n_novel_st_genomes": len(novel_st_genomes),
    "frac_known_with_overlap": round(len(same_st_genomes) / max(len(ecoli_known), 1), 4),
    "top_overlap_st": dict(Counter(ecoli_known[g]["st"] for g in same_st_genomes).most_common(10)),
}

# 分层映射（三层）
strata = {g: ("same_st" if g in same_st_genomes
              else "novel_st" if g in novel_st_genomes
              else "unknown_st") for g in liv}
with open(OUT / "liverpool_strata.json", "w") as fh:
    json.dump(strata, fh, indent=2)
with open(OUT / "st_overlap_summary.json", "w") as fh:
    json.dump(summary, fh, indent=2)

print(json.dumps(summary, indent=2, ensure_ascii=False))
print("\nstratum counts:", Counter(strata.values()))
