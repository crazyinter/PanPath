"""按具体 AMR Gene Family 统计严格 homolog 命中的基因组频率，确定可高置信区分的标签。"""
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
CARD = ROOT / "data/04_external/card"
M8 = ROOT / "data/03_processed/functional_label_m8_308/card_hits.m8"
CACHE = (_WORK / "panpath_anchor/pathB_cache")

prot_type = {}
for mtype in ["homolog", "variant", "overexpression", "knockout"]:
    for line in open(CARD / f"protein_fasta_protein_{mtype}_model.fasta"):
        if line.startswith(">"):
            h = line[1:]
            acc = h.split("|")[1] if h.startswith("gb|") else h.split()[0]
            prot_type[acc] = mtype

aro_family: dict[str, str] = {}
header = open(CARD / "aro_index.tsv").readline().rstrip("\n").split("\t")
ix = {nm: i for i, nm in enumerate(header)}
for line in open(CARD / "aro_index.tsv"):
    f = line.rstrip("\n").split("\t")
    if len(f) < len(header):
        continue
    aro_family[f[ix["Protein Accession"]]] = f[ix["AMR Gene Family"]]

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

node_best, node_bits = {}, {}
for line in open(M8):
    f = line.rstrip("\n").split("\t")
    if len(f) < 12 or prot_type.get(f[1]) != "homolog":
        continue
    pident, qcov, tcov, bits = float(f[2]), float(f[10]), float(f[11]), float(f[9])
    if pident >= 0.9 and qcov >= 0.9 and tcov >= 0.8:
        qn = nid2idx.get(f[0])
        if qn is not None and bits > node_bits.get(qn, -1):
            node_bits[qn] = bits; node_best[qn] = f[1]

# family -> nodes, genomes, dominant partition
fam_nodes = defaultdict(set)
for n, acc in node_best.items():
    fam = aro_family.get(acc, "UNKNOWN")
    fam_nodes[fam].add(n)

print(f"严格 homolog 节点 {len(node_best)}，归入 {len(fam_nodes)} 个 AMR Gene Family\n")
records = []
for fam, nodes in fam_nodes.items():
    gset = set()
    for n in nodes:
        gset |= node_genomes[n]
    parts = [int(part_id[n]) for n in nodes]
    dom = ["persistent", "shell", "cloud"][max(set(parts), key=parts.count)]
    records.append((fam, len(nodes), len(gset) / ng, dom))
records.sort(key=lambda r: -r[2])

print(f"{'AMR Gene Family':40s} {'#node':>5s} {'genome_freq':>11s} {'dom_part':>10s}")
for fam, nn, fr, dom in records:
    print(f"{fam[:40]:40s} {nn:5d} {fr:11.3f} {dom:>10s}")

freqs = np.array([r[2] for r in records])
print("\n=== 家族基因组频率分层 ===")
for lo, hi in [(0, 0.1), (0.1, 0.5), (0.5, 0.9), (0.9, 1.001)]:
    print(f"[{lo:.1f},{hi:.1f}): {int(((freqs>=lo)&(freqs<hi)).sum())} 个家族")
