#!/usr/bin/env python3
"""真实/模拟 reads 映射到该株自身 contig，检验位置覆盖均匀性与采样偏差。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[3])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable project root ---

import subprocess
from pathlib import Path

import numpy as np

ROOT = (_WORK / "panpath_anchor")
G = _ROOT
MM = "/root/miniforge3/envs/panpath-graph/bin/minimap2"
gid = "562.100023"
contig = G / f"data/04_external/pilot_fasta/{gid}.fasta"

# 先对自身 contig 建索引
self_mmi = ROOT / f"real_reads/{gid}.self.mmi"
subprocess.run([MM, "-d", str(self_mmi), str(contig)], check=True)


def self_map(fastq):
    proc = subprocess.run([MM, "-t", "4", "-N", "5", "--secondary=no",
                           str(self_mmi), str(fastq)],
                          capture_output=True, text=True, check=True)
    n = 0
    per_contig = {}
    ident = []
    for line in proc.stdout.splitlines():
        p = line.split("\t")
        n += 1
        ct = p[5]
        per_contig[ct] = per_contig.get(ct, 0) + 1
        ident.append(int(p[9]) / max(int(p[10]), 1))
    return n, per_contig, ident


rn, rc, ri = self_map(ROOT / f"real_reads/{gid}.300k.fastq")
sn, sc, si = self_map(ROOT / f"pilot/{gid}/R1.fastq")

print(f"REAL mapped to self: {rn} reads, identity median={np.median(ri):.3f}")
print(f"  contigs hit: {len(rc)} (total contigs in assembly: see below)")
print(f"SIM  mapped to self: {sn} reads, identity median={np.median(si):.3f}")
print(f"  contigs hit: {len(sc)}")

# 组装的 contig 总数
n_contigs = sum(1 for _ in open(contig) if _.startswith(">"))
print(f"\nassembly contigs total: {n_contigs}")

# 真实 reads 在 contig 上的覆盖：最大 contig 的命中分布
top_ct = max(rc, key=lambda k: rc[k])
print(f"\nreal reads on largest-hit contig {top_ct}: {rc[top_ct]}")
print("real per-contig hit share (top 5):",
      sorted([v / rn for v in rc.values()], reverse=True)[:5])
