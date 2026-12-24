#!/usr/bin/env python3
"""把提取的代表序列 header 从 locus 改为 node_<id>。"""
# --- portable work root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable work root ---

import json
from pathlib import Path

ROOT = (_WORK / "panpath_anchor")
node_rep = json.load(open(ROOT / "node_rep_locus.json"))
locus_to_node = {locus: node for node, locus in node_rep.items()}

src = ROOT / "node_rep_extracted.fasta"
dst = ROOT / "node_rep_cds.fasta"

n = 0
missing = set()
with src.open() as fin, dst.open("w") as fout:
    for line in fin:
        if line.startswith(">"):
            locus = line[1:].strip().split()[0]
            if locus not in locus_to_node:
                missing.add(locus)
                fout.write(line)
                continue
            n += 1
            fout.write(f">node_{locus_to_node[locus]}\n")
        else:
            fout.write(line)

print(f"renamed {n} sequences; missing={len(missing)}")
print(f"output {dst}")
