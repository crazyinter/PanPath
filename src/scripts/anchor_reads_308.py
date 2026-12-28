"""把模拟/真实 reads 锚定到 308 泛基因组图，输出节点证据。

MMseqs 数据库与工作目录位于 PANPATH_WORK 指向的 scratch 空间（默认仓库内
.work；指向 WSL 原生文件系统可避免 drvfs 随机 IO 拖慢）；映射小文件从仓库
读取，最终证据写回 holdout 目录。

流程：MMseqs 核酸搜索 reads → CDS 库 → convertalis m8 → 每条 read 取最佳
locus 命中 → 映射 family/node → 汇总节点证据。
--leave-self 时过滤命中到 holdout 基因组自身的 locus，模拟跨株锚定。

用法（WSL panpath-ml）：
  python src/scripts/anchor_reads_308.py --genome GCF_051521945.1 [--leave-self]
"""
from __future__ import annotations
# --- portable work root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable work root ---

import argparse
import csv
import gzip
import json
import shutil
import subprocess
from pathlib import Path

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
PROC = PROJECT_ROOT / "data/03_processed"
ANCHOR = PROC / "anchor_308"
LOCAL_ROOT = (_WORK / "panpath_anchor")
CDS_DB = LOCAL_ROOT / "mmseqs_db/cds_db"
MMSEQS = "/root/miniforge3/envs/panpath-graph/bin/mmseqs"

parser = argparse.ArgumentParser()
parser.add_argument("--genome", default="GCF_051521945.1")
parser.add_argument("--leave-self", action="store_true")
parser.add_argument("--threads", default="16")
args = parser.parse_args()

tag = "leave" if args.leave_self else "full"
holdout = PROC / f"holdout_{args.genome}"
# 搜索目录两种模式共享（m8 只生成一次），仅解析阶段按 tag 过滤
work = LOCAL_ROOT / f"work_{args.genome}_search"
work.mkdir(parents=True, exist_ok=True)
tmp = work / "tmp"

# locus → node / genome
locus_to_node = json.load(open(ANCHOR / "locus_to_node.json"))
locus_to_genome = {}
with gzip.open(ANCHOR / "anchor_mapping.csv.gz", "rt") as fh:
    for row in csv.DictReader(fh):
        locus_to_genome[row["locus"]] = row["genome"]

# 合并 R1/R2 为 query fasta（去重 read）
query_fa = work / "reads.fasta"
total_reads = 0
if not query_fa.exists():
    seen = set()
    with open(query_fa, "w") as out:
        for rname in ["R1.fastq.gz", "R2.fastq.gz"]:
            with gzip.open(holdout / rname, "rt") as fh:
                while True:
                    h = fh.readline()
                    if not h:
                        break
                    seq = fh.readline(); fh.readline(); fh.readline()
                    rid = h[1:].split()[0]
                    if rid not in seen:
                        seen.add(rid)
                        total_reads += 1
                        out.write(f">{rid}\n{seq}")
else:
    total_reads = sum(1 for _ in open(query_fa)) // 2

qdb = work / "qdb"
res = work / "res"
m8 = work / "hits.m8"
if not m8.exists():
    if not qdb.exists():
        subprocess.run([MMSEQS, "createdb", str(query_fa), str(qdb)],
                       check=True)
    if not res.exists():
        subprocess.run([MMSEQS, "search", str(qdb), str(CDS_DB), str(res),
                        str(tmp), "--search-type", "3",
                        "--threads", args.threads], check=True)
    fmt = "query,target,pident,qlen,alnlen,qstart,qend,evalue,bits"
    subprocess.run([MMSEQS, "convertalis", str(qdb), str(CDS_DB), str(res),
                    str(m8), "--format-output", fmt], check=True)

# 解析：每条 read 取 bits 最高命中
best = {}
with open(m8) as fh:
    for line in fh:
        p = line.rstrip().split("\t")
        q, t, pident = p[0], p[1], float(p[2])
        bits = float(p[8])
        if args.leave_self and locus_to_genome.get(t) == args.genome:
            continue
        if q not in best or bits > best[q][1]:
            best[q] = (t, bits, pident)

n_nodes = len(set(locus_to_node.values()))
node_reads = np.zeros(n_nodes, dtype=np.int32)
node_ident = np.zeros(n_nodes, dtype=np.float32)
mapped = 0
for q, (t, bits, pident) in best.items():
    node = locus_to_node.get(t)
    if node is None:
        continue
    node_reads[node] += 1
    node_ident[node] += pident
    mapped += 1

hit_nodes = int((node_reads > 0).sum())
mask = node_reads > 0
node_ident[mask] = node_ident[mask] / node_reads[mask]

out_npz = work / "node_evidence.npz"
np.savez(out_npz, node_reads=node_reads, node_ident=node_ident)
# 拷回 G 盘持久保存
g_target = holdout / f"node_evidence_{tag}.npz"
shutil.copy(out_npz, g_target)

print(f"模式 {tag}：总 reads {total_reads}，有命中 {mapped} "
      f"({mapped / total_reads:.3f}），锚定节点 {hit_nodes}/{n_nodes}")
print(f"节点 reads 中位 {np.median(node_reads[mask]):.0f}，"
      f"平均一致性 {node_ident[mask].mean():.3f}")
print("G 盘证据：", g_target)
