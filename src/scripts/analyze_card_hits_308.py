"""分析 CARD 命中分布，定位标签膨胀来源，并测试严格阈值策略。

建立 protein accession -> CARD 模型类型（homolog/variant/overexpression/knockout），
解析 card_hits.m8，按 pident/qcov/tcov/模型类型统计，再测试多组阈值。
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

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
CARD = ROOT / "data/04_external/card"
M8 = ROOT / "data/03_processed/functional_label_m8_308/card_hits.m8"
CACHE = (_WORK / "panpath_anchor/pathB_cache")

# 1. protein accession -> model type
prot_type: dict[str, str] = {}
for mtype in ["homolog", "variant", "overexpression", "knockout"]:
    fp = CARD / f"protein_fasta_protein_{mtype}_model.fasta"
    for line in open(fp):
        if line.startswith(">"):
            h = line[1:]
            if h.startswith("gb|"):
                acc = h.split("|")[1]
            else:
                acc = h.split()[0]
            prot_type[acc] = mtype
print(f"CARD protein accession 映射 {len(prot_type)}")

# 2. 解析 m8：每条 query 保留全部命中
rows = []
for line in open(M8):
    f = line.rstrip("\n").split("\t")
    if len(f) < 12:
        continue
    rows.append({
        "query": f[0], "target": f[1], "pident": float(f[2]),
        "alnlen": int(f[3]), "evalue": float(f[8]), "bits": float(f[9]),
        "qcov": float(f[10]), "tcov": float(f[11]),
        "mtype": prot_type.get(f[1], "unknown"),
    })
print(f"m8 命中行 {len(rows)}")

pi = np.array([r["pident"] for r in rows])
qc = np.array([r["qcov"] for r in rows])
tc = np.array([r["tcov"] for r in rows])
mt = np.array([r["mtype"] for r in rows])

print("\n=== 全体命中 pident/qcov/tcov 分位数 ===")
for nm, a in [("pident", pi), ("qcov", qc), ("tcov", tc)]:
    q = np.percentile(a, [10, 25, 50, 75, 90])
    print(f"{nm:7s} p10={q[0]:.3f} p25={q[1]:.3f} p50={q[2]:.3f} "
          f"p75={q[3]:.3f} p90={q[4]:.3f}")

print("\n=== 模型类型构成 ===")
for mtype in ["homolog", "variant", "overexpression", "knockout", "unknown"]:
    c = int((mt == mtype).sum())
    print(f"{mtype:15s} {c:7d} ({c/len(rows):.1%})")

# 3. 阈值策略：返回每 query 是否命中（取满足条件的最佳命中）
genome_nodes = pickle.load(open(CACHE / "genome_nodes.pkl", "rb"))
node_to_genomes: dict[str, list] = {}
for g, nds in genome_nodes.items():
    for n in nds:
        node_to_genomes.setdefault(n, []).append(g)

# query 内部 node id 顺序需要映射到整数索引：m8 query 是内部 node_id
pyg = __import__("torch").load(
    ROOT / "data/03_processed/pangenome_pyg_308.pt", weights_only=False)
nid2idx = {nid: i for i, nid in enumerate(pyg.node_id)}

def positive_nodes(allowed, min_pi, min_qc, min_tc, variant_min_pi=None):
    best: dict[str, float] = {}
    for r in rows:
        if r["mtype"] not in allowed:
            continue
        mpi = min_pi
        if variant_min_pi is not None and r["mtype"] == "variant":
            mpi = variant_min_pi
        if (r["pident"] >= mpi and r["qcov"] >= min_qc
                and r["tcov"] >= min_tc):
            if r["bits"] > best.get(r["query"], -1):
                best[r["query"]] = r["bits"]
    return {nid2idx[q] for q in best if q in nid2idx}

strategies = {
    "old(0.4/0.7,no_tcov,all)": (
        {"homolog", "variant", "overexpression", "knockout"}, 0.40, 0.70, 0.0, None),
    "homolog_only(0.8/0.8/0.8)": ({"homolog"}, 0.80, 0.80, 0.80, None),
    "homolog+var(0.8/0.8/0.8,var0.9)": (
        {"homolog", "variant"}, 0.80, 0.80, 0.80, 0.90),
    "homolog_strict(0.9/0.9/0.8)": ({"homolog"}, 0.90, 0.90, 0.80, None),
}

print("\n=== 策略对比：正节点数 & 单基因组内 AMR 正节点数分布 ===")
allg = sorted(genome_nodes)
for name, (allowed, mpi, mqc, mtc, vmpi) in strategies.items():
    pos = positive_nodes(allowed, mpi, mqc, mtc, vmpi)
    per_g = [len(pos & set(genome_nodes[g])) for g in allg]
    per_g = np.array(per_g)
    print(f"\n{name}")
    print(f"  正节点总数 {len(pos)}; 每基因组 min={per_g.min()} "
          f"med={int(np.median(per_g))} mean={per_g.mean():.1f} max={per_g.max()}")
