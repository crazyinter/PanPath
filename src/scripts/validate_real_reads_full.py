#!/usr/bin/env python3
"""用全部真实 reads 锚定节点库，与模拟 reads 图证据对照（修正 seqkit head 采样偏差）。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable project root ---

import csv
import subprocess
from pathlib import Path

import numpy as np

G = _ROOT
ROOT = (_WORK / "panpath_anchor")
REAL = ROOT / "real_reads"
MM = "/root/miniforge3/envs/panpath-graph/bin/minimap2"
MMI = ROOT / "node_rep.mmi"

sra_rows = list(csv.DictReader(open(G / "data/04_external/bvbrc/pilot_sra.csv")))
gid_set = {r["genome_id"] for r in sra_rows[:6]}

results = []
for gz in sorted(REAL.glob("*.fastq.gz")):
    gid = gz.name.replace(".fastq.gz", "")
    if gid not in gid_set:
        continue
    proc = subprocess.run([MM, "-t", "8", "-N", "30", "--secondary=yes",
                           str(MMI), str(gz)],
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
    print(f"{gid}: real(full) nodes={len(real_nodes)} sim nodes={len(sim_nodes)} "
          f"Jaccard={jac:.4f}")

mean_jac = np.mean([r[3] for r in results])
print(f"\nmean full-real vs sim Jaccard = {mean_jac:.4f}")

with open(G / "data/05_results/wp3_ast/real_reads_validation_full.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["genome_id", "real_full_nodes", "sim_nodes", "jaccard"])
    w.writerows(results)
