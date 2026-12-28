#!/usr/bin/env python3
"""把 pilot R1 reads 锚定到 308 图，输出节点证据。受控并行、断点续跑。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable project root ---

import csv
import json
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np

PROJECT = _ROOT
ANCHOR = PROJECT / "data/03_processed/anchor_308"
PILOT_WORK = _WORK / "panpath_anchor" / "pilot"
CDS_DB = _WORK / "panpath_anchor" / "mmseqs_db" / "cds_db"
MMSEQS = "/root/miniforge3/envs/panpath-graph/bin/mmseqs"
SEQKIT = "/root/miniforge3/envs/panpath-graph/bin/seqkit"
THREADS = "8"
WORKERS = 4

locus_to_node = json.load(open(ANCHOR / "locus_to_node.json"))
N_NODES = len(set(locus_to_node.values()))


def anchor_one(gid):
    gdir = PILOT_WORK / gid
    gwork = gdir / "graph"
    gwork.mkdir(parents=True, exist_ok=True)
    out_npz = gwork / "node_evidence.npz"
    if out_npz.exists():
        return gid, "cached", 0.0

    r1 = gdir / "R1.fastq"
    query_fa = gwork / "reads.fasta"
    if not query_fa.exists():
        subprocess.run([SEQKIT, "fq2fa", str(r1), "-o", str(query_fa)], check=True)

    qdb = gwork / "qdb"
    res = gwork / "res"
    m8 = gwork / "hits.m8"
    tmp = gwork / "tmp"
    t0 = time.time()
    if not qdb.exists():
        subprocess.run([MMSEQS, "createdb", str(query_fa), str(qdb)], check=True)
    if not m8.exists():
        subprocess.run([MMSEQS, "search", str(qdb), str(CDS_DB), str(res), str(tmp),
                        "--search-type", "3", "--threads", THREADS], check=True)
        fmt = "query,target,pident,alnlen,evalue,bits"
        subprocess.run([MMSEQS, "convertalis", str(qdb), str(CDS_DB), str(res),
                        str(m8), "--format-output", fmt], check=True)

    best = {}
    with open(m8) as fh:
        for line in fh:
            p = line.rstrip().split("\t")
            q, t, pident, bits = p[0], p[1], float(p[2]), float(p[5])
            if q not in best or bits > best[q][1]:
                best[q] = (t, bits, pident)

    node_reads = np.zeros(N_NODES, dtype=np.int32)
    node_ident = np.zeros(N_NODES, dtype=np.float32)
    mapped = 0
    for q, (t, bits, pident) in best.items():
        node = locus_to_node.get(t)
        if node is None:
            continue
        node_reads[node] += 1
        node_ident[node] += pident
        mapped += 1
    mask = node_reads > 0
    node_ident[mask] /= node_reads[mask]
    np.savez(out_npz, node_reads=node_reads, node_ident=node_ident)
    elapsed = time.time() - t0
    return gid, f"ok mapped={mapped} nodes={int(mask.sum())}", elapsed


def main():
    limit = int(sys.argv[1]) if len(sys.argv) > 1 else None
    with (PROJECT / "data/04_external/bvbrc/pilot_cohort.csv").open() as fh:
        gids = [r["genome_id"] for r in csv.DictReader(fh)]
    if limit:
        gids = gids[:limit]

    results = []
    with ThreadPoolExecutor(max_workers=WORKERS) as pool:
        futs = {pool.submit(anchor_one, gid): gid for gid in gids}
        done = 0
        for fut in as_completed(futs):
            results.append(fut.result())
            done += 1
            print(f"[{done}/{len(gids)}]", results[-1], flush=True)
    times = [r[2] for r in results if r[2] > 0]
    if times:
        print(f"\nmean search time={np.mean(times):.1f}s max={np.max(times):.1f}s")


if __name__ == "__main__":
    main()
