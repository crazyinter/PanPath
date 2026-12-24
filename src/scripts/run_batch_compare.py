"""批量对照：多个 holdout 基因组的图 vs 线性 reads 锚定覆盖（修正版）。

对每个基因组：wgsim 生成 reads（20 万对）→ 分别搜索 308 图库与 MG1655
线性库 → 用各自映射解析节点 → 整体与分区真实节点覆盖。输出汇总 CSV。

用法（WSL panpath-ml）：python src/scripts/run_batch_compare.py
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

ROOT = Path(__file__).resolve().parents[2]
PROC = ROOT / "data/03_processed"
ANCHOR = PROC / "anchor_308"
FEAT = PROC / "features_308"
RAW = ROOT / "data/01_raw/genomes"
BATCH = (_WORK / "panpath_anchor/batch")
MMSEQS = "/root/miniforge3/envs/panpath-graph/bin/mmseqs"
SEQKIT = "/root/miniforge3/envs/panpath-graph/bin/seqkit"
GRAPH_DB = str(_WORK / "panpath_anchor/mmseqs_db/cds_db")
LINEAR_DB = str(_WORK / "panpath_anchor/linear/mg1655_db")

GENOMES = ["GCF_051521945.1", "GCF_055393375.1", "GCF_055661385.1",
           "GCF_059719305.1", "GCF_060345225.1", "GCF_988230075.1",
           "GCF_988243485.1"]

locus_to_node = json.load(open(ANCHOR / "locus_to_node.json"))
locus_to_genome = {}
genome_to_nodes = {}
with gzip.open(ANCHOR / "anchor_mapping.csv.gz", "rt") as fh:
    for row in csv.DictReader(fh):
        l, gg, nn = row["locus"], row["genome"], int(row["node"])
        locus_to_genome[l] = gg
        genome_to_nodes.setdefault(gg, set()).add(nn)

mg_map = json.load(open((_WORK / "panpath_anchor/linear/mg_mapping.json")))
mg_to_node = {k: v["node"] for k, v in mg_map["mg_to_node"].items()}

data = __import__("torch").load(PROC / "pangenome_pyg_308.pt",
                                weights_only=False)
part_id = data["partition_id"]

def run(cmd):
    subprocess.run(cmd, check=True)

def get_reference(g, wd):
    fna = list(RAW.glob(f"{g}/*_genomic.fna"))
    if fna:
        return fna[0]
    gz = next(RAW.glob(f"{g}/*_genomic.fna.gz"))
    ref = wd / "ref.fna"
    if not ref.exists():
        with gzip.open(gz, "rt") as fin, open(ref, "w") as fout:
            fout.write(fin.read())
    return ref

def search_to_nodes(reads_fa, target_db, work, node_map,
                    leave_self=False, genome=None):
    work.mkdir(parents=True, exist_ok=True)
    qdb, res, m8 = work / "q", work / "r", work / "h.m8"
    if not m8.exists():
        run([MMSEQS, "createdb", str(reads_fa), str(qdb)])
        run([MMSEQS, "search", str(qdb), target_db, str(res), str(work / "tmp"),
             "--search-type", "3", "--threads", "16"])
        run([MMSEQS, "convertalis", str(qdb), target_db, str(res), str(m8),
             "--format-output", "query,target,bits"])
    nodes = set()
    for line in open(m8):
        q, t, bits = line.rstrip().split("\t")
        if leave_self and locus_to_genome.get(t) == genome:
            continue
        if t in node_map:
            nodes.add(node_map[t])
    return nodes

rows = []
for g in GENOMES:
    wd = BATCH / g; wd.mkdir(parents=True, exist_ok=True)
    ref = get_reference(g, wd)
    r1 = wd / "R1.fastq"
    if not r1.exists():
        run(["wgsim", "-e", "0.01", "-d", "350", "-s", "50", "-1", "150",
             "-2", "150", "-N", "200000", "-r", "0", "-R", "0",
             str(ref), str(r1), str(wd / "R2.fastq"), str(wd / "wgsim.log")])
    reads_fa = wd / "reads.fasta"
    if not reads_fa.exists():
        run([SEQKIT, "fq2fa", str(r1), "-o", str(reads_fa)])

    true_nodes = sorted(genome_to_nodes[g])
    graph_nodes = search_to_nodes(reads_fa, GRAPH_DB, wd / "graph",
                                  locus_to_node, leave_self=True, genome=g)
    linear_nodes = search_to_nodes(reads_fa, LINEAR_DB, wd / "linear",
                                   mg_to_node)

    rec = {"genome": g, "n_true": len(true_nodes)}
    for tag, nd in [("graph", graph_nodes), ("linear", linear_nodes)]:
        rec[f"{tag}_cov"] = len(nd & set(true_nodes)) / len(true_nodes)
        for pi, pn in enumerate(["persistent", "shell", "cloud"]):
            sub = {n for n in true_nodes if part_id[n] == pi}
            if sub:
                rec[f"{tag}_{pn}"] = len(nd & sub) / len(sub)
    rows.append(rec)
    print(f"{g}: graph {rec['graph_cov']:.3f} linear {rec['linear_cov']:.3f}",
          flush=True)

out = PROC / "holdout_batch"; out.mkdir(exist_ok=True)
fields = ["genome", "n_true", "graph_cov", "linear_cov",
          "graph_persistent", "linear_persistent", "graph_shell",
          "linear_shell", "graph_cloud", "linear_cloud"]
with open(out / "batch_compare.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=fields); w.writeheader()
    for r in rows:
        w.writerow({k: (round(v, 4) if isinstance(v, float) else v)
                    for k, v in r.items()})
print("\n汇总：", out / "batch_compare.csv")
