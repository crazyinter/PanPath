"""图 vs 线性：reads 锚定节点 → 样本表型的下游传递对比（7 holdout）。

对每株：图锚定节点与线性锚定节点分别 OR 出 124 类 AMR/VF 表型，
与真实节点金标准对比，报告 micro/macro recall/precision/F1 及
"仅图能恢复、线性完全丢失"的表型类。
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
import torch
from sklearn.metrics import f1_score, precision_score, recall_score

ROOT = Path(__file__).resolve().parents[2]
PROC = ROOT / "data/03_processed"
CLEAN = PROC / "clean_labels_308"
ANCHOR = PROC / "anchor_308"
BATCH = (_WORK / "panpath_anchor/batch")
CACHE = (_WORK / "panpath_anchor/pathB_cache")

HOLDOUTS = ["GCF_051521945.1", "GCF_055393375.1", "GCF_055661385.1",
            "GCF_059719305.1", "GCF_060345225.1", "GCF_988230075.1",
            "GCF_988243485.1"]

# 节点清洗标签（124 类）
node_lab = np.hstack([
    np.load(CLEAN / "acquired_amr_node_labels.npy"),
    np.load(CLEAN / "acquired_vf_node_labels.npy")]).astype(int)
amr_names = json.load(open(CLEAN / "acquired_amr_families.json"))
vf_names = json.load(open(CLEAN / "acquired_vf_names.json"))
names = amr_names + vf_names
ncls = node_lab.shape[1]

genome_nodes = pickle.load(open(CACHE / "genome_nodes.pkl", "rb"))
locus_to_node = json.load(open(ANCHOR / "locus_to_node.json"))
locus_genome = pickle.load(open(CACHE / "locus_genome.pkl", "rb"))
mg_map = json.load(open((_WORK / "panpath_anchor/linear/mg_mapping.json")))
mg_to_node = {k: v["node"] for k, v in mg_map["mg_to_node"].items()}

def parse_graph_nodes(g):
    done, nodes = set(), set()
    for line in open(BATCH / g / "graph/h.m8"):
        q, t = line.rstrip("\n").split("\t")[:2]
        if q in done or locus_genome.get(t) == g:
            continue
        if t in locus_to_node:
            nodes.add(locus_to_node[t]); done.add(q)
    return nodes

def parse_linear_nodes(g):
    done, nodes = set(), set()
    for line in open(BATCH / g / "linear/h.m8"):
        q, t = line.rstrip("\n").split("\t")[:2]
        if q in done:
            continue
        if t in mg_to_node:
            nodes.add(mg_to_node[t]); done.add(q)
    return nodes

def or_profile(nodes):
    v = np.zeros(ncls, dtype=int)
    for n in nodes:
        v |= node_lab[n]
    return v

rows, only_graph_classes = [], set()
for g in HOLDOUTS:
    true = set(genome_nodes[g])
    g_nodes, l_nodes = parse_graph_nodes(g), parse_linear_nodes(g)
    gold = or_profile(true)
    gp, lp = or_profile(g_nodes), or_profile(l_nodes)
    eval_c = np.where(gold > 0)[0]
    for j in eval_c:
        if gp[j] == 1 and lp[j] == 0:
            only_graph_classes.add(j)

    def metrics(pred):
        return {
            "P": precision_score(gold, pred, zero_division=0),
            "R": recall_score(gold, pred, zero_division=0),
            "F1": f1_score(gold, pred, zero_division=0)}
    gm, lm = metrics(gp), metrics(lp)
    rows.append({"genome": g, "n_gold": int(gold.sum()),
                 **{f"graph_{k}": v for k, v in gm.items()},
                 **{f"linear_{k}": v for k, v in lm.items()}})
    print(f"{g}: 金标准表型 {int(gold.sum())} | "
          f"图 F1={gm['F1']:.3f} R={gm['R']:.3f} | "
          f"线性 F1={lm['F1']:.3f} R={lm['R']:.3f}")

# 汇总
import csv
out = PROC / "holdout_batch/graph_vs_linear_phenotype.csv"
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)

print(f"\n=== 汇总（7 株均值）===")
for k in ["graph_F1", "graph_R", "linear_F1", "linear_R"]:
    print(f"{k:10s} {np.mean([r[k] for r in rows]):.4f}")
print(f"\n仅图能恢复、线性完全丢失的表型类 {len(only_graph_classes)} 个：")
for j in sorted(only_graph_classes):
    print(f"  {names[j][:55]}")
