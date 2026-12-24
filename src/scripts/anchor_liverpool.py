#!/usr/bin/env python3
"""Liverpool 762 株外部队列：wgsim 生成 reads，minimap2 图/线性双锚定，存 npz。

复刻 anchor_full.py 的特征管线，保证外部样本与 BV-BRC 训练样本同分布。
"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable project root ---

import json
import shutil
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np

BASE = _ROOT
FNADIR = BASE / "data/06_external/liverpool/genomes"
EVID = BASE / "data/06_external/liverpool/evidence"
WORK = (_WORK / "liverpool_work")
WGSIM = "/usr/bin/wgsim"
MM = "/root/miniforge3/envs/panpath-graph/bin/minimap2"
G_MMI = str(_WORK / "panpath_anchor/node_rep.mmi")
L_MMI = str(_WORK / "panpath_anchor/mg1655.mmi")
N_NODES = 22319
N_PAIRS = 300000
WORKERS = 22

mg_to_node = json.load(open(str(_WORK / "panpath_anchor/linear/mg_mapping.json")))["mg_to_node"]

EVID.mkdir(parents=True, exist_ok=True)
WORK.mkdir(parents=True, exist_ok=True)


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


def process(fna):
    gid = fna.stem
    out = EVID / f"{gid}.npz"
    if out.exists():
        return gid, "cached"
    gdir = WORK / gid
    gdir.mkdir(parents=True, exist_ok=True)
    r1 = gdir / "R1.fastq"
    try:
        wg = subprocess.run(
            [WGSIM, "-e", "0.01", "-d", "350", "-1", "150", "-2", "150",
             "-N", str(N_PAIRS), str(fna), str(r1), "/dev/null"],
            capture_output=True, text=True,
        )
        if wg.returncode != 0 or not r1.exists():
            return gid, "WGSIM_FAIL"
        gp = subprocess.run([MM, "-t", "2", "-N", "30", "--secondary=yes",
                             G_MMI, str(r1)], capture_output=True, text=True)
        lp = subprocess.run([MM, "-t", "2", "-N", "30", "--secondary=yes",
                             L_MMI, str(r1)], capture_output=True, text=True)
        gr, gi = parse_paf(gp.stdout, linear=False)
        lr, li = parse_paf(lp.stdout, linear=True)
        np.savez(out, g_reads=gr, g_ident=gi, l_reads=lr, l_ident=li)
        return gid, "ok"
    finally:
        shutil.rmtree(gdir, ignore_errors=True)


fnas = sorted(FNADIR.glob("*.fna"))
print(f"found {len(fnas)} fna files", flush=True)

results = []
t0 = time.time()
with ThreadPoolExecutor(max_workers=WORKERS) as pool:
    futs = {pool.submit(process, f): f for f in fnas}
    done = 0
    for fut in as_completed(futs):
        results.append(fut.result())
        done += 1
        if done % 50 == 0 or done == len(fnas):
            print(f"progress {done}/{len(fnas)} elapsed={time.time()-t0:.0f}s", flush=True)

bad = [r for r in results if r[1] not in ("ok", "cached")]
print(f"\ndone={len(results)} bad={len(bad)} time={time.time()-t0:.0f}s")
for r in bad[:30]:
    print(r)
