"""构建清洗版"获得性 AMR 基因家族"标签（节点级 + 样本级）。

规则：
  1. 严格 homolog 命中（pident>=0.9, qcov>=0.9, tcov>=0.8），只用 protein homolog model；
  2. 按 CARD AMR Gene Family 聚合，计算每家族在 308 基因组的出现频率；
  3. 获得性家族 = 频率 < 0.5（剔除 MFS/RND/ABC 等核心超家族与全局调控/孔蛋白）；
  4. 输出节点级成员标签与样本级（基因组）有/无多标签矩阵。

输出 data/03_processed/clean_labels_308/。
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
from collections import defaultdict
from pathlib import Path

import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[2]
CARD = ROOT / "data/04_external/card"
M8 = ROOT / "data/03_processed/functional_label_m8_308/card_hits.m8"
CACHE = (_WORK / "panpath_anchor/pathB_cache")
OUT = ROOT / "data/03_processed/clean_labels_308"
OUT.mkdir(parents=True, exist_ok=True)
FREQ_CUTOFF = 0.5

prot_type = {}
for mtype in ["homolog", "variant", "overexpression", "knockout"]:
    for line in open(CARD / f"protein_fasta_protein_{mtype}_model.fasta"):
        if line.startswith(">"):
            h = line[1:]
            acc = h.split("|")[1] if h.startswith("gb|") else h.split()[0]
            prot_type[acc] = mtype

aro_family = {}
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
N = len(pyg.node_id)
genome_nodes = pickle.load(open(CACHE / "genome_nodes.pkl", "rb"))
node_genomes = defaultdict(set)
for g, nds in genome_nodes.items():
    for n in nds:
        node_genomes[n].add(g)
ng = len(genome_nodes)
allg = sorted(genome_nodes)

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

node_family = {n: aro_family.get(acc, "UNKNOWN") for n, acc in node_best.items()}
fam_nodes = defaultdict(set)
for n, fam in node_family.items():
    fam_nodes[fam].add(n)

# 家族频率
fam_freq = {}
for fam, nodes in fam_nodes.items():
    gset = set()
    for n in nodes:
        gset |= node_genomes[n]
    fam_freq[fam] = len(gset) / ng

acquired = sorted([fam for fam, fr in fam_freq.items() if fr < FREQ_CUTOFF],
                  key=lambda f: fam_freq[f])
print(f"严格 homolog 节点 {len(node_best)}；家族 {len(fam_freq)}；"
      f"获得性家族（freq<{FREQ_CUTOFF}）{len(acquired)}")

K = len(acquired)
fam_index = {fam: j for j, fam in enumerate(acquired)}

# 节点级成员标签（1=该获得性家族成员，0=非成员/未知），稀疏多标签
node_lab = np.zeros((N, K), dtype=np.int8)
for n, fam in node_family.items():
    if fam in fam_index:
        node_lab[n, fam_index[fam]] = 1

# 样本级标签
sample_lab = np.zeros((ng, K), dtype=np.int8)
for gi, g in enumerate(allg):
    for n in genome_nodes[g]:
        fam = node_family.get(n)
        if fam in fam_index:
            sample_lab[gi, fam_index[fam]] = 1

np.save(OUT / "acquired_amr_node_labels.npy", node_lab)
np.save(OUT / "acquired_amr_sample_labels.npy", sample_lab)
json.dump(acquired, open(OUT / "acquired_amr_families.json", "w"),
          ensure_ascii=False, indent=2)
json.dump(fam_freq, open(OUT / "all_family_frequency.json", "w"), indent=2)

print("\n=== 获得性 AMR 家族样本标签 ===")
print(f"{'family':40s} {'freq':>6s} {'#pos':>5s}")
for fam in acquired:
    j = fam_index[fam]
    print(f"{fam[:40]:40s} {fam_freq[fam]:6.3f} {int(sample_lab[:,j].sum()):5d}")

nper = sample_lab.sum(axis=1)
print("\n每基因组获得性 AMR 家族数：",
      dict(sorted({int(k): int((nper == k).sum())
                   for k in set(nper)}.items())))
print(f"总标签密度（正样本占比）：{sample_lab.mean():.3f}")
