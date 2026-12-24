"""验证清洗后样本级 AMR 标签的区分度：只保留 shell/cloud 低频获得性节点，按机制 OR。"""
from __future__ import annotations
# --- portable work root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[3])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable work root ---

import pickle
from collections import Counter
from pathlib import Path

import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[3]
CARD = ROOT / "data/04_external/card"
M8 = ROOT / "data/03_processed/functional_label_m8_308/card_hits.m8"
CACHE = (_WORK / "panpath_anchor/pathB_cache")

MECH_MAP = {
    "antibiotic inactivation": "AMR_inactivation",
    "antibiotic target alteration": "AMR_target_alteration",
    "antibiotic efflux": "AMR_efflux",
    "antibiotic target protection": "AMR_target_protection",
    "antibiotic target replacement": "AMR_target_replacement",
    "reduced permeability to antibiotic": "AMR_reduced_permeability",
}
MECHS = list(MECH_MAP.values())

prot_type = {}
for mtype in ["homolog", "variant", "overexpression", "knockout"]:
    for line in open(CARD / f"protein_fasta_protein_{mtype}_model.fasta"):
        if line.startswith(">"):
            h = line[1:]
            acc = h.split("|")[1] if h.startswith("gb|") else h.split()[0]
            prot_type[acc] = mtype

aro_mech: dict[str, list] = {}
header = open(CARD / "aro_index.tsv").readline().rstrip("\n").split("\t")
ix = {nm: i for i, nm in enumerate(header)}
for line in open(CARD / "aro_index.tsv"):
    f = line.rstrip("\n").split("\t")
    if len(f) < len(header):
        continue
    ms = [m.strip() for m in f[ix["Resistance Mechanism"]].split(";") if m.strip()]
    aro_mech[f[ix["Protein Accession"]]] = ms

pyg = torch.load(ROOT / "data/03_processed/pangenome_pyg_308.pt",
                 weights_only=False)
nid2idx = {nid: i for i, nid in enumerate(pyg.node_id)}
part_id = pyg["partition_id"]
genome_nodes = pickle.load(open(CACHE / "genome_nodes.pkl", "rb"))
allg = sorted(genome_nodes)

# 节点 -> 最佳严格 homolog acc
node_best: dict[int, str] = {}
node_bits: dict[int, float] = {}
for line in open(M8):
    f = line.rstrip("\n").split("\t")
    if len(f) < 12 or prot_type.get(f[1]) != "homolog":
        continue
    pident, qcov, tcov, bits = float(f[2]), float(f[10]), float(f[11]), float(f[9])
    if pident >= 0.9 and qcov >= 0.9 and tcov >= 0.8:
        qn = nid2idx.get(f[0])
        if qn is not None and bits > node_bits.get(qn, -1):
            node_bits[qn] = bits; node_best[qn] = f[1]

# 节点 -> 受控机制集合
node_mechs: dict[int, set] = {}
for n, acc in node_best.items():
    ms = {MECH_MAP[m] for m in aro_mech.get(acc, []) if m in MECH_MAP}
    if ms:
        node_mechs[n] = ms

print(f"严格 homolog 节点 {len(node_best)}；映射到受控机制 {len(node_mechs)}")

def sample_matrix(accessory_only: bool):
    Y = np.zeros((len(allg), len(MECHS)), dtype=int)
    for gi, g in enumerate(allg):
        for n in genome_nodes[g]:
            if n not in node_mechs:
                continue
            if accessory_only and int(part_id[n]) == 0:
                continue
            for m in node_mechs[n]:
                Y[gi, MECHS.index(m)] = 1
    return Y

for tag, acc_only in [("含persistent(旧)", False), ("仅shell/cloud获得性(清洗)", True)]:
    Y = sample_matrix(acc_only)
    print(f"\n=== {tag} ===")
    print(f"{'mechanism':28s} {'#pos':>5s} {'#neg':>5s}")
    for j, m in enumerate(MECHS):
        pos = int((Y[:, j] == 1).sum())
        print(f"{m:28s} {pos:5d} {len(allg)-pos:5d}")
    nper = Y.sum(axis=1)
    print("每基因组正机制数分布：",
          dict(sorted(Counter(nper.tolist()).items())))
