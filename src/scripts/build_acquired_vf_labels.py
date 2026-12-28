"""构建清洗版"附属获得性毒力因子"标签（节点级 + 样本级）。

规则：严格核酸命中（pident>=0.9, qcov>=0.9, tcov>=0.8），按 VF 名称聚合，
保留基因组频率 < 0.5 的附属毒力因子，剔除核心持家。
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
M8 = ROOT / "data/03_processed/functional_label_m8_308/vfdb_hits.m8"
VFINFO = ROOT / "data/04_external/VF_info_file"
CACHE = (_WORK / "panpath_anchor/pathB_cache")
OUT = ROOT / "data/03_processed/clean_labels_308"
OUT.mkdir(parents=True, exist_ok=True)
FREQ_CUTOFF = 0.5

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
    if len(f) < 12:
        continue
    vfid = f[1].split("|")[0]
    pident, qcov, tcov, bits = float(f[2]), float(f[10]), float(f[11]), float(f[9])
    if pident >= 0.9 and qcov >= 0.9 and tcov >= 0.8:
        qn = nid2idx.get(f[0])
        if qn is not None and bits > node_bits.get(qn, -1):
            node_bits[qn] = bits; node_best[qn] = vfid

node_vf = {n: vf_meta.get(vfid, (vfid, "NA"))[0]
           for n, vfid in node_best.items()}
vf_nodes = defaultdict(set)
for n, name in node_vf.items():
    vf_nodes[name].add(n)

vf_freq = {}
for name, nodes in vf_nodes.items():
    gset = set()
    for n in nodes:
        gset |= node_genomes[n]
    vf_freq[name] = len(gset) / ng

acquired = sorted([v for v, fr in vf_freq.items() if fr < FREQ_CUTOFF],
                  key=lambda v: vf_freq[v])
K = len(acquired)
vf_index = {name: j for j, name in enumerate(acquired)}
print(f"严格 VF 节点 {len(node_best)}；毒力因子 {len(vf_freq)}；"
      f"附属获得性（freq<{FREQ_CUTOFF}）{K}")

node_lab = np.zeros((N, K), dtype=np.int8)
for n, name in node_vf.items():
    if name in vf_index:
        node_lab[n, vf_index[name]] = 1

sample_lab = np.zeros((ng, K), dtype=np.int8)
for gi, g in enumerate(allg):
    for n in genome_nodes[g]:
        name = node_vf.get(n)
        if name in vf_index:
            sample_lab[gi, vf_index[name]] = 1

np.save(OUT / "acquired_vf_node_labels.npy", node_lab)
np.save(OUT / "acquired_vf_sample_labels.npy", sample_lab)
json.dump(acquired, open(OUT / "acquired_vf_names.json", "w"),
          ensure_ascii=False, indent=2)

nper = sample_lab.sum(axis=1)
print(f"标签密度 {sample_lab.mean():.3f}")
print("每基因组附属 VF 数：",
      dict(sorted({int(k): int((nper == k).sum())
                   for k in set(nper)}.items())))
print(f"完全无附属 VF 的基因组：{int((nper == 0).sum())}")
