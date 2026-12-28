#!/usr/bin/env python3
"""批量用 minimap2 把 pilot reads 锚定到 MG1655 线性参考，再映射到图节点。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable project root ---

import csv
import json
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np

ROOT = (_WORK / "panpath_anchor")
MMI = ROOT / "mg1655.mmi"
MM = "/root/miniforge3/envs/panpath-graph/bin/minimap2"
N_NODES = 22319
WORKERS = 8

mg_to_node = json.load(open(ROOT / "linear/mg_mapping.json"))["mg_to_node"]

with open(str(_ROOT / "data/04_external/bvbrc/pilot_cohort.csv")) as fh:
    gids = [row["genome_id"] for row in csv.DictReader(fh)]


def anchor(gid):
    gdir = ROOT / "pilot" / gid
    out = gdir / "node_evidence_linear.npz"
    if out.exists():
        return gid, "cached"
    r1 = gdir / "R1.fastq"
    proc = subprocess.run(
        [MM, "-t", "4", "-N", "30", "--secondary=yes", str(MMI), str(r1)],
        capture_output=True, text=True,
    )
    if proc.returncode != 0:
        return gid, f"FAILED {proc.stderr[:100]}"

    best = {}
    for line in proc.stdout.splitlines():
        p = line.split("\t")
        q = p[0]
        mg_id = p[5]
        matches, blocklen = int(p[9]), int(p[10])
        if q not in best or matches > best[q][1]:
            best[q] = (mg_id, matches, blocklen)

    node_reads = np.zeros(N_NODES, dtype=np.int32)
    node_ident = np.zeros(N_NODES, dtype=np.float32)
    for q, (mg_id, matches, blocklen) in best.items():
        info = mg_to_node.get(mg_id)
        if info is None:
            continue  # 线性 CDS 无法映射到图节点
        node = info["node"]
        node_reads[node] += 1
        node_ident[node] += matches / max(blocklen, 1)
    mask = node_reads > 0
    node_ident[mask] /= node_reads[mask]
    np.savez(out, node_reads=node_reads, node_ident=node_ident)
    return gid, f"ok nodes={int(mask.sum())}"


results = []
t0 = time.time()
with ThreadPoolExecutor(max_workers=WORKERS) as pool:
    futs = {pool.submit(anchor, gid): gid for gid in gids}
    done = 0
    for fut in as_completed(futs):
        results.append(fut.result())
        done += 1
        if done % 50 == 0 or done == len(gids):
            print(f"progress {done}/{len(gids)} elapsed={time.time()-t0:.0f}s", flush=True)

failed = [r for r in results if "FAILED" in r[1]]
print(f"\ndone={len(results)} failed={len(failed)} total time={time.time()-t0:.0f}s")
for r in failed:
    print(r)
