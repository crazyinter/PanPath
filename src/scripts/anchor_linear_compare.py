"""图 vs 线性参考对照：同一 holdout reads 锚定 MG1655 库，对比节点与功能覆盖。

线性命中 mg1655 CDS → mg_to_node → 图节点；图策略复用 node_evidence。
按真实节点覆盖、分区分层、功能恢复三方面对比。

用法（WSL panpath-ml）：python src/scripts/anchor_linear_compare.py
"""
from __future__ import annotations
# --- portable work root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable work root ---

import csv
import gzip
import json
import subprocess
from pathlib import Path

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
PROC = PROJECT_ROOT / "data/03_processed"
ANCHOR = PROC / "anchor_308"
FEAT = PROC / "features_308"
LINEAR = (_WORK / "panpath_anchor/linear")
SEARCH = (_WORK / "panpath_anchor/work_GCF_051521945.1_search")
MMSEQS = "/root/miniforge3/envs/panpath-graph/bin/mmseqs"
GENOME = "GCF_051521945.1"

node_labels = np.load(FEAT / "functional_labels.npy")
label_names = json.load(open(FEAT / "functional_label_names.json"))
data = torch_load = __import__("torch").load(
    PROC / "pangenome_pyg_308.pt", weights_only=False)
part_id = data["partition_id"]
part_names = ["persistent", "shell", "cloud"]

# 真实节点
true_nodes = set()
with gzip.open(ANCHOR / "anchor_mapping.csv.gz", "rt") as fh:
    for row in csv.DictReader(fh):
        if row["genome"] == GENOME:
            true_nodes.add(int(row["node"]))
true_nodes = sorted(true_nodes)

# 图策略锚定节点
graph_ev = np.load(PROC / f"holdout_{GENOME}/node_evidence_leave.npz")
graph_nodes = set(np.where(graph_ev["node_reads"] >= 2)[0])

# 线性锚定
qdb = LINEAR / "cmp_qdb"; res = LINEAR / "cmp_res"; m8 = LINEAR / "cmp_hits.m8"
if not m8.exists():
    subprocess.run([MMSEQS, "createdb", str(SEARCH / "reads.fasta"), str(qdb)],
                   check=True)
    subprocess.run([MMSEQS, "search", str(qdb),
                    str(LINEAR / "mg1655_db"), str(res), str(LINEAR / "tmp2"),
                    "--search-type", "3", "--threads", "16"], check=True)
    subprocess.run([MMSEQS, "convertalis", str(qdb), str(LINEAR / "mg1655_db"),
                    str(res), str(m8), "--format-output",
                    "query,target,bits"], check=True)

mg_map = json.load(open(LINEAR / "mg_mapping.json"))["mg_to_node"]
linear_nodes = set()
for line in open(m8):
    q, t, bits = line.rstrip().split("\t")
    if t in mg_map:
        linear_nodes.add(mg_map[t]["node"])

# 1. 真实节点覆盖
def cov(nodes):
    return len(set(nodes) & set(true_nodes))
print(f"真实节点 {len(true_nodes)}")
print(f"图策略：覆盖 {cov(graph_nodes)} ({cov(graph_nodes)/len(true_nodes):.3f})")
print(f"线性参考：覆盖 {cov(linear_nodes)} ({cov(linear_nodes)/len(true_nodes):.3f})")

# 2. 分区分层
print("\n按分区真实节点覆盖：")
print(f"{'partition':12s} {'真实':>6s} {'图覆盖':>8s} {'线性覆盖':>10s} {'线性丢失':>10s}")
for pi, pn in enumerate(part_names):
    sub = [n for n in true_nodes if part_id[n] == pi]
    gc = len(set(sub) & graph_nodes); lc = len(set(sub) & linear_nodes)
    print(f"{pn:12s} {len(sub):6d} {gc:8d} {lc:10d} {len(sub)-lc:10d}")

# 3. 功能恢复
def funcs(nodes):
    v = set()
    for n in nodes:
        for j in range(node_labels.shape[1]):
            if node_labels[n, j] == 1:
                v.add(j)
    return v
gold_f = funcs(true_nodes); gf = funcs(graph_nodes); lf = funcs(linear_nodes)
print(f"\n金标准功能 {len(gold_f)} 类")
print(f"图策略恢复 {len(gf & gold_f)} 类，线性恢复 {len(lf & gold_f)} 类")
miss = sorted(gold_f - lf)
print("线性参考丢失功能：", [label_names[j] for j in miss])

np.savez(PROC / f"holdout_{GENOME}/linear_compare.npz",
         graph_nodes=np.array(sorted(graph_nodes)),
         linear_nodes=np.array(sorted(linear_nodes)),
         true_nodes=np.array(true_nodes))
