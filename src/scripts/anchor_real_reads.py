#!/usr/bin/env python3
"""WP15 真实 Illumina reads 锚定：minimap2 双锚定到节点代表库与 MG1655。

扫描已完整下载（无 .aria2 残留）的 isolate，把 R1+R2 一起锚定，
聚合节点 reads 数与一致性，存真实证据 npz。
"""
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

BASE = _ROOT
FASTQ = BASE / "data/06_external/liverpool/real_reads/fastq"
OUT = BASE / "data/06_external/liverpool/real_evidence"
OUT.mkdir(parents=True, exist_ok=True)
MM = "/root/miniforge3/envs/panpath-graph/bin/minimap2"
G_MMI = str(_WORK / "panpath_anchor/node_rep.mmi")
L_MMI = str(_WORK / "panpath_anchor/mg1655.mmi")
N_NODES = 22319

mg_to_node = json.load(open(str(_WORK / "panpath_anchor/linear/mg_mapping.json")))["mg_to_node"]


def parse_paf(stdout, linear=False):
    best = {}
    for line in stdout.splitlines():
        p = line.split("\t")
        q = p[0]
        matches, blocklen = int(p[9]), int(p[10])
        if q not in best or matches > best[q][1]:
            best[q] = (p[5], matches, blocklen)
    reads = np.zeros(N_NODES, dtype=np.int32)
    ident = np.zeros(N_NODES, dtype=np.float32)
    for q, (target, matches, blocklen) in best.items():
        if linear:
            info = mg_to_node.get(target)
            if info is None:
                continue
            node = info["node"]
        else:
            node = int(target.replace("node_", ""))
        reads[node] += 1
        ident[node] += matches / max(blocklen, 1)
    mask = reads > 0
    ident[mask] /= reads[mask]
    return reads, ident


isolates = sorted(d.name for d in FASTQ.iterdir() if d.is_dir())
done = 0
t0 = time.time()
for iso in isolates:
    d = FASTQ / iso
    fqs = sorted(d.glob("*.fastq.gz"))
    # 要求两个文件都完整下载
    if len(fqs) < 2 or any(Path(str(f) + ".aria2").exists() for f in fqs):
        continue
    outf = OUT / f"{iso}.npz"
    if outf.exists():
        done += 1
        continue
    gp = subprocess.run([MM, "-t", "4", "-N", "30", "--secondary=yes",
                        G_MMI, *[str(f) for f in fqs]],
                       capture_output=True, text=True)
    lp = subprocess.run([MM, "-t", "4", "-N", "30", "--secondary=yes",
                        L_MMI, *[str(f) for f in fqs]],
                       capture_output=True, text=True)
    gr, gi = parse_paf(gp.stdout, linear=False)
    lr, li = parse_paf(lp.stdout, linear=True)
    np.savez(outf, g_reads=gr, g_ident=gi, l_reads=lr, l_ident=li)
    done += 1
    if done % 10 == 0:
        print(f"anchored {done} isolates, elapsed={time.time()-t0:.0f}s", flush=True)

print(f"finished real anchoring: {done} isolates, total time={time.time()-t0:.0f}s")
