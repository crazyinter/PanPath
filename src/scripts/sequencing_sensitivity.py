#!/usr/bin/env python3
"""WP9 实验2：不同测序错误率与读长下的锚定覆盖、identity 与归属稳健性。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable project root ---

import json
import subprocess
from pathlib import Path

import numpy as np

G = _ROOT
OUT = G / "data/05_results/wp9_robust"
WORK = (_WORK / "wp9_sens")
WORK.mkdir(parents=True, exist_ok=True)
ROOT = (_WORK / "panpath_anchor")
WGSIM, MM = "/usr/bin/wgsim", "/root/miniforge3/envs/panpath-graph/bin/minimap2"
ECOLI_FA = G / "data/04_external/full_fasta/562.100023.fasta"
N_READS, N_NODES, T = 300_000, 22319, 16

true_nodes = set(np.where(np.load(G/"data/04_external/mock_evidence/ecoli_1.npz")["g_reads"] > 0)[0])
bidx = np.load(G/"data/05_results/wp6_mock/background_node_index.npz")
specific = bidx["bg_species"] == 0

ERR_RATES = [0.005, 0.01, 0.02]
READ_LENS = [100, 150, 250]


def aggregate(paf):
    best = {}
    for line in paf.splitlines():
        p = line.split("\t")
        q = p[0]
        matches, blocklen = int(p[9]), int(p[10])
        node = int(p[5].replace("node_", ""))
        if q not in best or matches > best[q][1]:
            best[q] = (node, matches, blocklen)
    reads = np.zeros(N_NODES, np.int32)
    ident = np.zeros(N_NODES, np.float32)
    for node, matches, blocklen in best.values():
        reads[node] += 1
        ident[node] += matches/max(blocklen, 1)
    m = reads > 0
    ident[m] /= reads[m]
    return reads, ident


rows = []
for e in ERR_RATES:
    for L in READ_LENS:
        fq = WORK / f"e{e}_L{L}.fastq"
        subprocess.run([WGSIM, "-e", str(e), "-d", str(int(L*2.3)),
                        "-1", str(L), "-2", str(L), "-N", str(N_READS),
                        str(ECOLI_FA), str(fq), "/dev/null"], check=True)
        proc = subprocess.run([MM, "-t", str(T), "-N", "30", "--secondary=yes",
                               str(ROOT/"node_rep.mmi"), str(fq)],
                              capture_output=True, text=True)
        reads, ident = aggregate(proc.stdout)
        hit = set(np.where(reads > 0)[0])
        tp = hit & true_nodes
        sp_reads = float(reads[specific].sum())
        rows.append({
            "error_rate": e, "read_length": L,
            "nodes_hit": len(hit), "true_coverage": round(len(tp)/len(true_nodes), 4),
            "fp_nodes": len(hit-true_nodes),
            "mean_identity": round(float(np.average(ident[reads > 0],
                                                   weights=reads[reads > 0])), 4),
            "specific_read_fraction": round(sp_reads/N_READS, 4),
        })
        print(f"e={e} L={L}: cov={len(tp)/len(true_nodes):.4f} FP={len(hit-true_nodes)} "
              f"ident={rows[-1]['mean_identity']} sp={sp_reads/N_READS:.4f}", flush=True)

json.dump(rows, open(OUT/"sequencing_sensitivity.json", "w"), indent=2)
cov = [r["true_coverage"] for r in rows]
print(f"\ncoverage range across conditions: {min(cov):.4f} - {max(cov):.4f}")
