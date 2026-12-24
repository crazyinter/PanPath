#!/usr/bin/env python3
"""同一株真实 vs 模拟 reads 的 minimap2 全指标对照。"""
# --- portable work root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[3])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable work root ---

import subprocess
from pathlib import Path

import numpy as np

ROOT = (_WORK / "panpath_anchor")
MM = "/root/miniforge3/envs/panpath-graph/bin/minimap2"
MMI = str(ROOT / "node_rep.mmi")
gid = "562.100023"


def run_map(fastq):
    proc = subprocess.run([MM, "-t", "4", "-N", "30", "--secondary=yes",
                           MMI, str(fastq)], capture_output=True, text=True, check=True)
    reads = {}
    for line in proc.stdout.splitlines():
        p = line.split("\t")
        q = p[0]
        rec = {
            "target": p[5], "len": int(p[1]), "matches": int(p[9]),
            "block": int(p[10]), "mapq": int(p[11]),
        }
        if q not in reads or rec["matches"] > reads[q]["matches"]:
            reads[q] = rec
    return reads


real = run_map(ROOT / f"real_reads/{gid}.300k.fastq")
sim = run_map(ROOT / f"pilot/{gid}/R1.fastq")

for name, reads in [("REAL", real), ("SIM", sim)]:
    lens = [r["len"] for r in reads.values()]
    ident = [r["matches"] / max(r["block"], 1) for r in reads.values()]
    mapq = [r["mapq"] for r in reads.values()]
    print(f"=== {name} (n={len(reads)}) ===")
    print(f"  read len: median={np.median(lens):.0f} mean={np.mean(lens):.0f} min={min(lens)}")
    print(f"  identity: median={np.median(ident):.3f} mean={np.mean(ident):.3f}")
    print(f"  MAPQ: median={np.median(mapq):.0f} mean={np.mean(mapq):.1f}")
    print(f"  MAPQ=0 share: {np.mean(np.array(mapq)==0):.3f}")
    nodes = set(r["target"] for r in reads.values())
    print(f"  distinct nodes: {len(nodes)}")
    print()
