#!/usr/bin/env python3
"""PanPath 直接锚定 vs 组装-RGI 的 AMR 检测准确性对比。

以各方法在满丰度（梯度1）的 AMR 命中集合为参照，计算每个低丰度梯度保留
满丰度命中的比例（召回保持率），并报告命中规模。PanPath 用 AMR 节点集合，
RGI 用去重后的 AMR 基因家族命中。
"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable project root ---

import csv
from pathlib import Path

import numpy as np

BASE = _ROOT
WORK = (_WORK / "assembly_compare")
GRADS = ["1", "0.5", "0.1", "0.05", "0.01", "0.001"]

# AMR 节点集合（节点在任一个抗生素上被标注为获得性 AMR）
node_lab = np.load(BASE / "data/03_processed/clean_labels_308/acquired_amr_node_labels.npy")
amr_nodes = set(np.flatnonzero(node_lab.sum(axis=1) > 0).tolist())
print(f"AMR 节点集合大小: {len(amr_nodes)}")


def panpath_hits(g):
    """从 PAF 提取命中的 AMR 节点集合。"""
    hits = set()
    with open(WORK / f"ecoli_{g}/panpath.paf") as fh:
        for line in fh:
            target = line.split("\t")[5]
            if target.startswith("node_"):
                n = int(target[5:])
                if n in amr_nodes:
                    hits.add(n)
    return hits


def rgi_hits(g):
    """从 RGI txt 提取去重的 AMR 基因家族命中。"""
    path = WORK / f"ecoli_{g}/rgi.txt"
    if not path.exists():
        return set()
    hits = set()
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            fam = r["AMR Gene Family"].strip()
            if fam:
                hits.add(fam)
    return hits


pan_ref = panpath_hits("1")
rgi_ref = rgi_hits("1")
print(f"满丰度参照：PanPath {len(pan_ref)} AMR 节点，RGI {len(rgi_ref)} 基因家族\n")

print(f"{'梯度':>6} | {'PanPath命中':>9} {'保持率':>7} | {'RGI命中':>8} {'保持率':>7}")
out = []
for g in GRADS:
    ph = panpath_hits(g)
    rh = rgi_hits(g)
    p_ret = len(ph & pan_ref) / len(pan_ref)
    r_ret = len(rh & rgi_ref) / len(rgi_ref)
    out.append((g, len(ph), p_ret, len(rh), r_ret))
    print(f"{g:>6} | {len(ph):>9} {p_ret:>7.3f} | {len(rh):>8} {r_ret:>7.3f}")

import json
json.dump([{"gradient": g, "panpath_hits": ph, "panpath_retention": pr,
            "rgi_hits": rh, "rgi_retention": rr} for g, ph, pr, rh, rr in out],
          open(BASE / "data/05_results/wp18_assembly/accuracy_retention.json", "w"),
          indent=2)
