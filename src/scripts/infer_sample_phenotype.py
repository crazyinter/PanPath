"""WP3.3 样本级功能推理（路径 A：基于节点证据的直接推断）。

金标准：留出基因组真实节点的 functional_labels 逐列 OR。
预测：reads 锚定节点的 functional_labels 逐列 OR（full / leave 两模式）。
逐类输出 precision/recall/F1，并报告锚定对真实节点的覆盖。

用法（WSL panpath-ml）：
  python src/scripts/infer_sample_phenotype.py --genome GCF_051521945.1
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
from pathlib import Path

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
PROC = PROJECT_ROOT / "data/03_processed"
ANCHOR = PROC / "anchor_308"
FEAT = PROC / "features_308"

parser = argparse.ArgumentParser()
parser.add_argument("--genome", default="GCF_051521945.1")
parser.add_argument("--min-reads", type=int, default=2)
args = parser.parse_args()

node_labels = np.load(FEAT / "functional_labels.npy")
label_names = json.load(open(FEAT / "functional_label_names.json"))
ncls = node_labels.shape[1]

# 该基因组真实节点（去重）
true_nodes = set()
with gzip.open(ANCHOR / "anchor_mapping.csv.gz", "rt") as fh:
    for row in csv.DictReader(fh):
        if row["genome"] == args.genome:
            true_nodes.add(int(row["node"]))
true_nodes = sorted(true_nodes)

def or_profile(nodes):
    vec = np.zeros(ncls, dtype=int)
    for n in nodes:
        for j in range(ncls):
            if node_labels[n, j] == 1:
                vec[j] = 1
    return vec

gold = or_profile(true_nodes)

results = {}
for tag in ["full", "leave"]:
    ev = np.load(PROC / f"holdout_{args.genome}/node_evidence_{tag}.npz")
    reads = ev["node_reads"]
    anchored = np.where(reads >= args.min_reads)[0]
    covered = len(set(anchored) & set(true_nodes))
    pred = or_profile(anchored)
    results[tag] = (pred, covered, len(anchored))

print(f"真实节点 {len(true_nodes)}")
for tag, (pred, covered, nanch) in results.items():
    print(f"\n[{tag}] 锚定节点 {nanch}，覆盖真实节点 {covered}"
          f"({covered/len(true_nodes):.3f})")
    print(f"{'class':28s} {'gold':>5s} {'pred':>5s} {'P':>6s} {'R':>6s} {'F1':>6s}")
    tp = fp = fn = 0
    for j, name in enumerate(label_names):
        g, p = gold[j], pred[j]
        if g == 0 and p == 0:
            continue
        P = tp_l = 0
        tt = 1 if g and p else 0
        pp = 1 if p else 0
        gg = 1 if g else 0
        prec = tt / pp if pp else 0.0
        rec = tt / gg if gg else 0.0
        f1 = 2 * prec * rec / (prec + rec) if prec + rec else 0.0
        tp += tt; fp += pp - tt; fn += gg - tt
        print(f"{name:28s} {g:5d} {p:5d} {prec:6.3f} {rec:6.3f} {f1:6.3f}")
    microP = tp / (tp + fp) if tp + fp else 0
    microR = tp / (tp + fn) if tp + fn else 0
    microF1 = (2 * microP * microR / (microP + microR)
               if microP + microR else 0)
    print(f"{'micro (有正样本类)':28s} {'':5s} {'':5s} "
          f"{microP:6.3f} {microR:6.3f} {microF1:6.3f}")
