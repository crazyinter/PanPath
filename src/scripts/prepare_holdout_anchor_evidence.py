"""准备 7 个 holdout 的 reads 锚定证据：节点 -> 支持 reads 数（leave-self 跨株）。

批量 m8 仅含 query,target,bits（已按 bits 降序）。每条 read 取首个通过
leave-self 过滤且可映射的 target 节点，统计每节点 reads 支持数。
输出至 PANPATH_WORK 下 panpath_anchor/pathB_cache/holdout_anchor_evidence.pkl。
"""
from __future__ import annotations
# --- portable work root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable work root ---

import json
import pickle
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ANCHOR = ROOT / "data/03_processed/anchor_308"
BATCH = (_WORK / "panpath_anchor/batch")
CACHE = (_WORK / "panpath_anchor/pathB_cache")

HOLDOUTS = ["GCF_051521945.1", "GCF_055393375.1", "GCF_055661385.1",
            "GCF_059719305.1", "GCF_060345225.1", "GCF_988230075.1",
            "GCF_988243485.1"]

locus_to_node = json.load(open(ANCHOR / "locus_to_node.json"))
locus_genome = pickle.load(open(CACHE / "locus_genome.pkl", "rb"))
genome_nodes = pickle.load(open(CACHE / "genome_nodes.pkl", "rb"))

# 节点基因组频率
node_genomes = {}
for g, nds in genome_nodes.items():
    for n in nds:
        node_genomes.setdefault(n, set()).add(g)
ng = len(genome_nodes)
node_freq = {n: len(gs) / ng for n, gs in node_genomes.items()}

evidence = {}
for g in HOLDOUTS:
    m8 = BATCH / g / "graph/h.m8"
    node_reads: dict[int, int] = {}
    done_reads: set[str] = set()
    # m8 已按 query 分组、组内按 bits 降序；每个 read 只取首个通过过滤的节点
    for line in open(m8):
        parts = line.rstrip("\n").split("\t")
        q, t = parts[0], parts[1]
        if q in done_reads:
            continue
        if locus_genome.get(t) == g:  # leave-self，继续看该 read 后续行
            continue
        if t in locus_to_node:
            node = locus_to_node[t]
            node_reads[node] = node_reads.get(node, 0) + 1
            done_reads.add(q)
    evidence[g] = node_reads
    print(f"{g}: 锚定节点 {len(node_reads)}，命中 reads {sum(node_reads.values())}")

with open(CACHE / "holdout_anchor_evidence.pkl", "wb") as fh:
    pickle.dump({"node_reads": evidence, "node_freq": node_freq}, fh)
print("-> holdout_anchor_evidence.pkl")
