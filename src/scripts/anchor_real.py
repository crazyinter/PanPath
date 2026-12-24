#!/usr/bin/env python3
"""对真实宏基因组 R1 做图/线性双锚定，输出节点证据 npz（与 mock 同参数）。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable project root ---

import json
import subprocess
import time
from pathlib import Path

import numpy as np

ROOT = (_WORK / "panpath_anchor")
WORK = (_WORK / "real_stool")
OUT = (_ROOT / "data/04_external/real_evidence")
OUT.mkdir(parents=True, exist_ok=True)
MM = "/root/miniforge3/envs/panpath-graph/bin/minimap2"
N_NODES = 22319
T = 16
mg_to_node = json.load(open(ROOT / "linear/mg_mapping.json"))["mg_to_node"]
fq = WORK / "ERR10298189_1.fastq.gz"
tag = "ERR10298189"


def run_minimap(mmi, fastq):
    proc = subprocess.run([MM, "-t", str(T), "-N", "30", "--secondary=yes",
                           str(mmi), str(fastq)], capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(proc.stderr[:200])
    return proc.stdout


def aggregate(paf, linear=False):
    best = {}
    n_aligned = 0
    for line in paf.splitlines():
        p = line.split("\t")
        q = p[0]
        matches, blocklen = int(p[9]), int(p[10])
        if linear:
            info = mg_to_node.get(p[5])
            if info is None:
                continue
            node = info["node"]
        else:
            node = int(p[5].replace("node_", ""))
        n_aligned += 1
        if q not in best or matches > best[q][1]:
            best[q] = (node, matches, blocklen)
    reads = np.zeros(N_NODES, dtype=np.int32)
    ident = np.zeros(N_NODES, dtype=np.float32)
    for node, matches, blocklen in best.values():
        reads[node] += 1
        ident[node] += matches / max(blocklen, 1)
    m = reads > 0
    ident[m] /= reads[m]
    return reads, ident, len(best)


t0 = time.time()
g_paf = run_minimap(ROOT / "node_rep.mmi", fq)
g_reads, g_ident, g_best = aggregate(g_paf)
l_paf = run_minimap(ROOT / "mg1655.mmi", fq)
l_reads, l_ident, l_best = aggregate(l_paf, linear=True)
np.savez(OUT / f"{tag}.npz", g_reads=g_reads, g_ident=g_ident,
         l_reads=l_reads, l_ident=l_ident)
print(f"{tag}: total_reads=1012566 graph_assigned_reads={g_best} "
      f"graph_nodes={int((g_reads > 0).sum())} linear_assigned={l_best} "
      f"linear_nodes={int((l_reads > 0).sum())} elapsed={time.time()-t0:.0f}s",
      flush=True)
print("done")
