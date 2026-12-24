"""分析 VF 命中：identity/coverage 分布、类别构成、按具体毒力因子的基因组频率分层。"""
from __future__ import annotations
# --- portable work root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[3])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable work root ---

import pickle
from collections import defaultdict
from pathlib import Path

import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[3]
M8 = ROOT / "data/03_processed/functional_label_m8_308/vfdb_hits.m8"
VFINFO = ROOT / "data/04_external/VF_info_file"
CACHE = (_WORK / "panpath_anchor/pathB_cache")

# VFid -> (name, category)
vf_meta = {}
header = open(VFINFO).readline().rstrip("\n").split("\t")
ix = {nm: i for i, nm in enumerate(header)}
for line in open(VFINFO):
    f = line.rstrip("\n").split("\t")
    if len(f) < len(header):
        continue
    vf_meta[f[ix["VFid"]]] = (f[ix["VF"]], f[ix["category"]])

pyg = torch.load(ROOT / "data/03_processed/pangenome_pyg_308.pt",
                 weights_only=False)
nid2idx = {nid: i for i, nid in enumerate(pyg.node_id)}
part_id = pyg["partition_id"]
genome_nodes = pickle.load(open(CACHE / "genome_nodes.pkl", "rb"))
node_genomes = defaultdict(set)
for g, nds in genome_nodes.items():
    for n in nds:
        node_genomes[n].add(g)
ng = len(genome_nodes)

rows = []
for line in open(M8):
    f = line.rstrip("\n").split("\t")
    if len(f) < 12:
        continue
    vfid = f[1].split("|")[0]
    rows.append({"q": f[0], "vfid": vfid, "pident": float(f[2]),
                 "qcov": float(f[10]), "tcov": float(f[11]),
                 "bits": float(f[9])})
print(f"VF 命中行 {len(rows)}")
pi = np.array([r["pident"] for r in rows])
qc = np.array([r["qcov"] for r in rows])
tc = np.array([r["tcov"] for r in rows])
for nm, a in [("pident", pi), ("qcov", qc), ("tcov", tc)]:
    q = np.percentile(a, [10, 50, 90])
    print(f"{nm:7s} p10={q[0]:.2f} p50={q[1]:.2f} p90={q[2]:.2f}")

# 严格命中：节点 -> 最佳 VFid（0.9/0.9/0.8）
node_best, node_bits = {}, {}
for r in rows:
    if r["pident"] >= 0.9 and r["qcov"] >= 0.9 and r["tcov"] >= 0.8:
        qn = nid2idx.get(r["q"])
        if qn is not None and r["bits"] > node_bits.get(qn, -1):
            node_bits[qn] = r["bits"]; node_best[qn] = r["vfid"]
print(f"\n严格 VF 正节点 {len(node_best)}")

# 按 VF name 聚合
name_nodes = defaultdict(set)
name_cat = {}
for n, vfid in node_best.items():
    name, cat = vf_meta.get(vfid, (vfid, "NA"))
    name_nodes[name].add(n)
    name_cat[name] = cat

records = []
for name, nodes in name_nodes.items():
    gset = set()
    for n in nodes:
        gset |= node_genomes[n]
    records.append((name, len(nodes), len(gset) / ng, name_cat[name]))
records.sort(key=lambda r: -r[2])

freqs = np.array([r[2] for r in records])
print(f"具体毒力因子数 {len(records)}")
print("\n=== 基因组频率分层 ===")
for lo, hi in [(0, 0.1), (0.1, 0.5), (0.5, 0.9), (0.9, 1.001)]:
    c = int(((freqs >= lo) & (freqs < hi)).sum())
    print(f"[{lo:.1f},{hi:.1f}): {c}")

print("\n=== 低频（<0.5，附属获得性）毒力因子 ===")
for name, nn, fr, cat in records:
    if fr < 0.5:
        print(f"freq={fr:.3f} {cat[:22]:22s} {name[:48]}")
