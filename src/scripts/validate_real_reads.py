#!/usr/bin/env python3
"""下载 6 株真实 R1，minimap2 锚定，与模拟 reads 图证据对照。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable project root ---

import csv
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np

G = _ROOT
ROOT = (_WORK / "panpath_anchor")
REAL = ROOT / "real_reads"
REAL.mkdir(exist_ok=True)
MM = "/root/miniforge3/envs/panpath-graph/bin/minimap2"
SEQKIT = "/root/miniforge3/envs/panpath-graph/bin/seqkit"
MMI = ROOT / "node_rep.mmi"

sra_rows = list(csv.DictReader(open(G / "data/04_external/bvbrc/pilot_sra.csv")))
chosen = sra_rows[:6]


def resolve(run):
    url = (f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={run}"
           "&result=read_run&fields=fastq_ftp&format=tsv")
    out = subprocess.run(["curl", "-s", url], capture_output=True, text=True).stdout
    ftps = out.strip().split("\n")[1].split("\t")[1].split(";")
    r1 = [f for f in ftps if f.endswith("_1.fastq.gz")]
    return "https://" + (r1[0] if r1 else ftps[0])


def download(r):
    gid, run = r["genome_id"], r["sra_accession"]
    gz = REAL / f"{gid}.fastq.gz"
    if not gz.exists():
        url = resolve(run)
        subprocess.run(["curl", "-s", "-L", "-C", "-",
                        "--retry", "10", "--retry-all-errors",
                        "--retry-delay", "3", "--connect-timeout", "30",
                        "-o", str(gz), url], check=True)
    return gid, gz


t0 = time.time()
files = []
with ThreadPoolExecutor(max_workers=6) as pool:
    futs = [pool.submit(download, r) for r in chosen]
    for fut in as_completed(futs):
        files.append(fut.result())
        print("downloaded:", fut.result()[0], f"{time.time()-t0:.0f}s", flush=True)

print(f"\nall downloads done in {time.time()-t0:.0f}s, anchoring...\n")

# 锚定并与模拟证据对照
results = []
for gid, gz in sorted(files):
    sub = REAL / f"{gid}.300k.fastq"
    subprocess.run([SEQKIT, "head", "-n", "300000", str(gz)],
                   stdout=open(sub, "w"), check=True)
    proc = subprocess.run([MM, "-t", "4", "-N", "30", "--secondary=yes",
                           str(MMI), str(sub)],
                          capture_output=True, text=True, check=True)
    best = {}
    for line in proc.stdout.splitlines():
        p = line.split("\t")
        q = p[0]; node = int(p[5].replace("node_", "")); m = int(p[9])
        if q not in best or m > best[q]:
            best[q] = node
    real_nodes = set(best.values())

    sim = np.load(ROOT / f"pilot/{gid}/node_evidence_minimap.npz")
    sim_nodes = set(np.where(sim["node_reads"] > 0)[0])
    inter = len(real_nodes & sim_nodes); union = len(real_nodes | sim_nodes)
    jac = inter / union
    results.append((gid, len(real_nodes), len(sim_nodes), jac))
    print(f"{gid}: real nodes={len(real_nodes)} sim nodes={len(sim_nodes)} Jaccard={jac:.4f}")

mean_jac = np.mean([r[3] for r in results])
print(f"\nmean real-vs-sim Jaccard = {mean_jac:.4f}")

with open(G / "data/05_results/wp3_ast/real_reads_validation.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["genome_id", "real_nodes", "sim_nodes", "jaccard"])
    w.writerows(results)
