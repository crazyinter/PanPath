"""准备 MG1655 线性参考：CDS 映射到图节点并建独立 MMseqs 库。

1. 解压 MG1655 CDS，header 简化为 mg1655_<n>，记录原 locus_tag/protein_id；
2. MMseqs 核酸搜索 MG1655 CDS → 308 cds_db，取最佳命中 locus → node；
3. 建 MG1655 独立 MMseqs 库，供 reads 锚定对照。

用法（WSL panpath-ml）：python src/scripts/prepare_linear_reference.py
"""
from __future__ import annotations
# --- portable work root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable work root ---

import json
import re
import subprocess
from pathlib import Path

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
PROC = PROJECT_ROOT / "data/03_processed"
ANCHOR = PROC / "anchor_308"
MG = PROJECT_ROOT / "data/01_raw/reference_MG1655"
LOCAL = (_WORK / "panpath_anchor/linear")
LOCAL.mkdir(parents=True, exist_ok=True)
MMSEQS = "/root/miniforge3/envs/panpath-graph/bin/mmseqs"
CDS_DB = str(_WORK / "panpath_anchor/mmseqs_db/cds_db")

locus_to_node = json.load(open(ANCHOR / "locus_to_node.json"))

# 1. 解压并简化 header
simple_fa = LOCAL / "mg1655_cds.fasta"
meta = {}
raw = subprocess.run(["zcat", str(next(MG.glob("*cds_from_genomic.fna.gz")))],
                     capture_output=True, text=True, check=True).stdout
n = 0
with open(simple_fa, "w") as out:
    for block in raw.strip().split(">"):
        if not block:
            continue
        lines = block.splitlines()
        head = lines[0]
        m = re.search(r"locus_tag=([^\]]+)", head)
        pid = re.search(r"protein_id=([^\]]+)", head)
        cid = f"mg1655_{n:04d}"
        meta[cid] = {"locus_tag": m.group(1) if m else None,
                     "protein_id": pid.group(1) if pid else None}
        out.write(f">{cid}\n" + "\n".join(lines[1:]) + "\n")
        n += 1

# 2. 搜索 MG1655 CDS → 308 cds_db
qdb = LOCAL / "mg_qdb"; res = LOCAL / "mg_res"; m8 = LOCAL / "mg_hits.m8"
if not m8.exists():
    subprocess.run([MMSEQS, "createdb", str(simple_fa), str(qdb)], check=True)
    subprocess.run([MMSEQS, "search", str(qdb), CDS_DB, str(res),
                    str(LOCAL / "tmp"), "--search-type", "3",
                    "--threads", "16"], check=True)
    subprocess.run([MMSEQS, "convertalis", str(qdb), CDS_DB, str(res), str(m8),
                    "--format-output",
                    "query,target,pident,alnlen,qstart,qend,evalue,bits"],
                   check=True)

# 取每个 MG1655 CDS 最佳命中 → node
best = {}
for line in open(m8):
    p = line.rstrip().split("\t")
    q, t, bits = p[0], p[1], float(p[7])
    if q not in best or bits > best[q][1]:
        best[q] = (t, bits, float(p[2]))
mg_to_node = {}
for cid, info in meta.items():
    if cid in best:
        t, bits, pident = best[cid]
        node = locus_to_node.get(t)
        if node is not None:
            mg_to_node[cid] = {"node": node, "pident": pident}
json.dump({"meta": meta, "mg_to_node": mg_to_node},
          open(LOCAL / "mg_mapping.json", "w"), indent=2)

# 3. 建 MG1655 独立库
mg_db = LOCAL / "mg1655_db"
subprocess.run([MMSEQS, "createdb", str(simple_fa), str(mg_db)], check=True)

mapped = len(mg_to_node)
print(f"MG1655 CDS {n}，可映射到图节点 {mapped} ({mapped/n:.3f})")
idents = [v["pident"] for v in mg_to_node.values()]
print(f"映射一致性中位 {np.median(idents):.1f}%，覆盖唯一节点 "
      f"{len(set(v['node'] for v in mg_to_node.values()))}")
print("线性库：", mg_db)
