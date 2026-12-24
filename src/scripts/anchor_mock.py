#!/usr/bin/env python3
"""对7个混合mock样本分别做图/线性锚定，输出节点证据npz。"""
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
WORK = (_WORK / "mock_work")
OUT = (_ROOT / "data/04_external/mock_evidence")
OUT.mkdir(parents=True, exist_ok=True)
MM = "/root/miniforge3/envs/panpath-graph/bin/minimap2"
N_NODES = 22319
T = 16
mg_to_node = json.load(open(ROOT / "linear/mg_mapping.json"))["mg_to_node"]
samples = sorted(WORK.glob("ecoli_*.fastq"), key=lambda p: -p.stat().st_size)


def run_minimap(mmi, fastq):
    proc = subprocess.run([MM, "-t", str(T), "-N", "30", "--secondary=yes",
                           str(mmi), str(fastq)], capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(proc.stderr[:200])
    return proc.stdout


def aggregate(paf, linear=False):
    best = {}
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
        if q not in best or matches > best[q][1]:
            best[q] = (node, matches, blocklen)
    reads = np.zeros(N_NODES, dtype=np.int32)
    ident = np.zeros(N_NODES, dtype=np.float32)
    for node, matches, blocklen in best.values():
        reads[node] += 1
        ident[node] += matches / max(blocklen, 1)
    m = reads > 0
    ident[m] /= reads[m]
    return reads, ident


t0 = time.time()
for fq in samples:
    tag = fq.stem
    g_paf = run_minimap(ROOT / "node_rep.mmi", fq)
    g_reads, g_ident = aggregate(g_paf)
    l_paf = run_minimap(ROOT / "mg1655.mmi", fq)
    l_reads, l_ident = aggregate(l_paf, linear=True)
    np.savez(OUT / f"{tag}.npz", g_reads=g_reads, g_ident=g_ident,
             l_reads=l_reads, l_ident=l_ident)
    print(f"{tag}: graph_nodes={int((g_reads>0).sum())} "
          f"linear_nodes={int((l_reads>0).sum())} elapsed={time.time()-t0:.0f}s",
          flush=True)
print("done")
