"""构建 308 泛基因组 reads 锚定统一映射：locus_tag → family → node。

整合 ppanggolin_run/table/*.tsv（每个基因组一个，含 gene/family/坐标/分区），
结合 PyG node_id 得到节点索引，输出：
- anchor_mapping.csv.gz：每行一个基因（locus, genome, family, node, partition,
  contig, start, stop, strand）
- locus_to_node.json：locus → node 索引（供快速解析）
用法（WSL panpath-ml）：python src/scripts/build_anchor_mapping_308.py
"""
from __future__ import annotations

import csv
import gzip
import json
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

import torch

RUN = PROJECT_ROOT / "graphs/gene_graph_308/ppanggolin_run"
PROC = PROJECT_ROOT / "data/03_processed"
OUT = PROC / "anchor_308"
OUT.mkdir(parents=True, exist_ok=True)

data = torch.load(PROC / "pangenome_pyg_308.pt", weights_only=False)
fam_to_node = {fid: i for i, fid in enumerate(data.node_id)}

records = []
locus_to_node = {}
table_files = sorted((RUN / "table").glob("*.tsv"))
for tf in table_files:
    genome = tf.stem
    with open(tf) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            fam = row["family"]
            node = fam_to_node.get(fam)
            if node is None:
                continue
            locus = row["gene"]
            records.append((
                locus, genome, fam, node, row["partition"],
                row["contig"], row["start"], row["stop"], row["strand"],
            ))
            locus_to_node[locus] = node

with gzip.open(OUT / "anchor_mapping.csv.gz", "wt", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["locus", "genome", "family", "node", "partition",
                "contig", "start", "stop", "strand"])
    w.writerows(records)

with open(OUT / "locus_to_node.json", "w") as fh:
    json.dump(locus_to_node, fh)

print(f"table 文件 {len(table_files)}，基因记录 {len(records)}")
print(f"唯一 locus {len(locus_to_node)}，覆盖节点 "
      f"{len(set(locus_to_node.values()))}/{data.num_nodes}")
print("输出：", OUT)
