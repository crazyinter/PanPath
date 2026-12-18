#!/usr/bin/env python3
"""全量 9412 株：wgsim 生成 R1，minimap2 图/线性双锚定，存 npz 后清理（流式）。"""
import csv
import json
import shutil
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np

BASE = Path("/mnt/g/DoubaoData/chats/2026-12-17/PanPath")
FASTADIR = BASE / "data/04_external/full_fasta"
EVID = BASE / "data/04_external/full_evidence"
WORK = Path("/root/full_work")
WGSIM = "/usr/bin/wgsim"
MM = "/root/miniforge3/envs/panpath-graph/bin/minimap2"
G_MMI = "/root/panpath_anchor/node_rep.mmi"
L_MMI = "/root/panpath_anchor/mg1655.mmi"
N_NODES = 22319
N_PAIRS = 300000
WORKERS = 22

mg_to_node = json.load(open("/root/panpath_anchor/linear/mg_mapping.json"))["mg_to_node"]

with open(BASE / "data/04_external/bvbrc/full_cohort.csv") as fh:
    gids = [r["genome_id"] for r in csv.DictReader(fh)]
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


def process(gid):
    out = EVID / f"{gid}.npz"
    if out.exists():
        return gid, "cached"
    fasta = FASTADIR / f"{gid}.fasta"
    if not fasta.exists():
        return gid, "NO_FASTA"
    gdir = WORK / gid
    gdir.mkdir(parents=True, exist_ok=True)
    r1 = gdir / "R1.fastq"
    try:
        wg = subprocess.run(
            [WGSIM, "-e", "0.01", "-d", "350", "-1", "150", "-2", "150",
             "-N", str(N_PAIRS), str(fasta), str(r1), "/dev/null"],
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


results = []
t0 = time.time()
with ThreadPoolExecutor(max_workers=WORKERS) as pool:
    futs = {pool.submit(process, gid): gid for gid in gids}
    done = 0
    for fut in as_completed(futs):
        results.append(fut.result())
        done += 1
        if done % 200 == 0 or done == len(gids):
            print(f"progress {done}/{len(gids)} elapsed={time.time()-t0:.0f}s", flush=True)

bad = [r for r in results if r[1] not in ("ok", "cached")]
print(f"\ndone={len(results)} bad={len(bad)} time={time.time()-t0:.0f}s")
for r in bad[:30]:
    print(r)
