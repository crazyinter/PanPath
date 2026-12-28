#!/usr/bin/env python3
"""KP 第二物种锚定预处理。

解析 PPanGGOLiN 全部 table，建立 family→node 编号，为每个 family 选一个
代表 gene，从对应 fasta 按坐标提取 CDS（处理反向互补），输出节点代表
fasta、family 映射与完整 anchor 记录。
"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
import gzip
import json
from pathlib import Path

BASE = _ROOT
RUN = BASE / "data/07_kpneumoniae/ppanggolin_out"
FASTA_DIR = BASE / "data/07_kpneumoniae/fasta"
OUT = BASE / "data/07_kpneumoniae/anchor"
OUT.mkdir(parents=True, exist_ok=True)

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s):
    return s.translate(COMP)[::-1]


def load_fasta(path):
    """返回 {header第一token: 序列}。"""
    seqs, name, buf = {}, None, []
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


# 1. 解析全部 table，建立 family 顺序与代表 gene
family_order = []
family_seen = set()
representative = {}   # family -> (genome, contig, start, stop, strand)
records = []
table_files = sorted((RUN / "table").glob("*.tsv"))
for tf in table_files:
    genome = tf.stem
    with open(tf) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            fam = row["family"]
            if fam not in family_seen:
                family_seen.add(fam)
                family_order.append(fam)
                representative[fam] = (genome, row["contig"],
                                       int(row["start"]), int(row["stop"]),
                                       row["strand"])
            records.append((row["gene"], genome, fam, row["partition"],
                            row["contig"], row["start"], row["stop"],
                            row["strand"]))

fam_to_node = {f: i for i, f in enumerate(family_order)}
print(f"family 节点数: {len(family_order)}；基因记录: {len(records)}")

# 2. 按代表 gene 所在基因组分组，批量加载 fasta 提取 CDS
rep_by_genome = {}
for fam, (genome, contig, start, stop, strand) in representative.items():
    rep_by_genome.setdefault(genome, []).append((fam, contig, start, stop, strand))

node_rep = {}
for genome, items in rep_by_genome.items():
    seqs = load_fasta(FASTA_DIR / f"{genome}.fasta")
    for fam, contig, start, stop, strand in items:
        src = seqs[contig]
        lo, hi = min(start, stop), max(start, stop)
        # table 坐标为 1-based 闭区间
        cds = src[lo - 1:hi]
        if strand == "-":
            cds = revcomp(cds)
        node_rep[fam_to_node[fam]] = cds.upper()

assert len(node_rep) == len(family_order)

# 3. 输出节点代表 fasta
with open(OUT / "node_rep.fasta", "w") as fh:
    for node in range(len(family_order)):
        fh.write(f">node_{node}\n")
        s = node_rep[node]
        for i in range(0, len(s), 60):
            fh.write(s[i:i + 60] + "\n")

with open(OUT / "family_to_node.json", "w") as fh:
    json.dump(fam_to_node, fh, indent=2)

with gzip.open(OUT / "anchor_mapping.csv.gz", "wt", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["locus", "genome", "family", "node", "partition",
                "contig", "start", "stop", "strand"])
    for (locus, genome, fam, partition, contig, start, stop, strand) in records:
        w.writerow([locus, genome, fam, fam_to_node[fam], partition,
                    contig, start, stop, strand])

# 分区统计
part_count = {}
for fam in family_order:
    p = representative[fam][0]  # placeholder
# 用代表记录的 partition
part_of = {}
for (locus, genome, fam, partition, *_) in records:
    part_of[fam] = partition
for fam in family_order:
    part_count[part_of[fam]] = part_count.get(part_of[fam], 0) + 1

print("分区分布:", part_count)
print("输出:", OUT)
