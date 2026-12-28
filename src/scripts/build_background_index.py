#!/usr/bin/env python3
"""用9个背景物种完整contig锚定节点代表，构建无采样遗漏的背景可解释节点图。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable project root ---

import json
import subprocess
from pathlib import Path

import numpy as np

ROOT = (_WORK / "panpath_anchor")
MS = (_ROOT / "data/04_external/mock_species")
OUT = (_ROOT / "data/05_results/wp6_mock")
MM = "/root/miniforge3/envs/panpath-graph/bin/minimap2"
N = 22319

# 每节点：被几个背景物种命中、最高 identity、总命中块数
bg_species = np.zeros(N, dtype=np.int16)
bg_ident = np.zeros(N, dtype=np.float32)
bg_blocks = np.zeros(N, dtype=np.int32)
detail = {}

for fa in sorted(MS.glob("*.fasta")):
    sp = fa.stem
    proc = subprocess.run([MM, "-t", "16", "-N", "50", "--secondary=yes",
                           "-c", str(ROOT / "node_rep.mmi"), str(fa)],
                          capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(proc.stderr[:200])
    seen = {}
    for line in proc.stdout.splitlines():
        p = line.split("\t")
        node = int(p[5].replace("node_", ""))
        matches, blocklen = int(p[9]), int(p[10])
        ident = matches / max(blocklen, 1)
        bg_blocks[node] += 1
        if node not in seen or ident > seen[node]:
            seen[node] = ident
    for node, ident in seen.items():
        bg_species[node] += 1
        bg_ident[node] = max(bg_ident[node], ident)
    detail[sp] = len(seen)
    print(f"{sp}: hits {len(seen)} nodes", flush=True)

explainable = np.where(bg_species > 0)[0]
np.savez(OUT / "background_node_index.npz", bg_species=bg_species,
         bg_ident=bg_ident, bg_blocks=bg_blocks)
json.dump({"per_species_nodes": detail,
           "n_explainable": int(len(explainable))},
          open(OUT / "background_index_meta.json", "w"), indent=2)
print(f"\n背景可解释节点全集={len(explainable)} / {N}")
print("各物种命中：", detail)
