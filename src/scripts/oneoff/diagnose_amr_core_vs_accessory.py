"""诊断严格 AMR 命中：按基因组出现频率与分区，区分核心持家决定因子 vs 获得性耐药基因。"""
from __future__ import annotations
# --- portable work root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[3])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable work root ---

import json
import pickle
from collections import Counter
from pathlib import Path

import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[3]
CARD = ROOT / "data/04_external/card"
M8 = ROOT / "data/03_processed/functional_label_m8_308/card_hits.m8"
CACHE = (_WORK / "panpath_anchor/pathB_cache")

# accession -> model type
prot_type = {}
for mtype in ["homolog", "variant", "overexpression", "knockout"]:
    for line in open(CARD / f"protein_fasta_protein_{mtype}_model.fasta"):
        if line.startswith(">"):
            h = line[1:]
            acc = h.split("|")[1] if h.startswith("gb|") else h.split()[0]
            prot_type[acc] = mtype

# accession -> ARO -> name/mechanism/family
aro_index = {}
header = open(CARD / "aro_index.tsv").readline().rstrip("\n").split("\t")
idx = {nm: i for i, nm in enumerate(header)}
for line in open(CARD / "aro_index.tsv"):
    f = line.rstrip("\n").split("\t")
    if len(f) < len(header):
        continue
    aro_index[f[idx["Protein Accession"]]] = {
        "name": f[idx["ARO Name"]], "family": f[idx["AMR Gene Family"]],
        "mech": f[idx["Resistance Mechanism"]], "aro": f[idx["ARO Accession"]]}

pyg = torch.load(ROOT / "data/03_processed/pangenome_pyg_308.pt",
                 weights_only=False)
nid2idx = {nid: i for i, nid in enumerate(pyg.node_id)}
part_id = pyg["partition_id"]
genome_nodes = pickle.load(open(CACHE / "genome_nodes.pkl", "rb"))
node_genomes = {}
for g, nds in genome_nodes.items():
    for n in nds:
        node_genomes.setdefault(n, set()).add(g)
ng = len(genome_nodes)

# 严格 homolog 命中：节点 -> 最佳 accession
best = {}
for line in open(M8):
    f = line.rstrip("\n").split("\t")
    if len(f) < 12 or prot_type.get(f[1]) != "homolog":
        continue
    pident, qcov, tcov, bits = float(f[2]), float(f[10]), float(f[11]), float(f[9])
    if pident >= 0.9 and qcov >= 0.9 and tcov >= 0.8:
        qn = nid2idx.get(f[0])
        if qn is not None and bits > best.get(qn, {}).get("bits", -1):
            best[qn] = {"acc": f[1], "bits": bits}

print(f"严格 homolog 正节点 {len(best)}")
# 按分区 & 基因组频率
part_cnt = Counter(int(part_id[n]) for n in best)
pname = ["persistent", "shell", "cloud"]
print("\n按分区：", {pname[k]: v for k, v in part_cnt.items()})
freq = np.array([len(node_genomes[n]) / ng for n in best])
for lo, hi in [(0, 0.1), (0.1, 0.5), (0.5, 0.9), (0.9, 1.001)]:
    c = int(((freq >= lo) & (freq < hi)).sum())
    print(f"基因组频率 [{lo:.1f},{hi:.1f}): {c}")

print("\n=== 高频（>=90% 基因组）严格命中节点（前 25）===")
high = sorted(best, key=lambda n: -len(node_genomes[n]))[:25]
for n in high:
    info = aro_index.get(best[n]["acc"], {})
    print(f"node {n:6d} {pname[int(part_id[n])]:10s} "
          f"freq={len(node_genomes[n])/ng:.2f} {info.get('name','?')[:45]:45s} "
          f"[{info.get('mech','?')[:35]}]")

# 低频（获得性、附属）命中数
low_nodes = [n for n in best if len(node_genomes[n]) / ng < 0.5]
print(f"\n低频(<50%基因组，获得性耐药候选)节点数：{len(low_nodes)}")
print("示例：")
for n in low_nodes[:15]:
    info = aro_index.get(best[n]["acc"], {})
    print(f"  {pname[int(part_id[n])]:10s} freq={len(node_genomes[n])/ng:.2f} "
          f"{info.get('name','?')[:50]}")
