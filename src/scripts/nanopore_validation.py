#!/usr/bin/env python3
"""#9 真实纳米孔长读长端到端验证（PRJEB73819, E. coli 4 run）。

将真实 ONT reads 用 minimap2 map-ont 锚定到图/线性索引，统计锚定质量，
并在全量 BV-BRC 表型头上推理，检验高错误率长读长下的稳定性。
金标准为已知菌株的 ESBL 携带情况（NCTC13441、INN2 为 ESBL 阳性）。
"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable project root ---

import gzip
import json
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

BASE = _ROOT
FQDIR = BASE / "data/06_external/rase/ecoli_fastq"
OUT = BASE / "data/05_results/wp10_extension"
MM = "/root/miniforge3/envs/panpath-graph/bin/minimap2"
G_MMI = str(_WORK / "panpath_anchor/node_rep.mmi")
L_MMI = str(_WORK / "panpath_anchor/mg1655.mmi")
N_NODES = 22319

TARGET_ABS = [
    "amoxicillin/clavulanic acid", "ampicillin", "cefoxitin", "ciprofloxacin",
    "ertapenem", "gentamicin", "meropenem", "piperacillin/tazobactam",
]
mg_to_node = json.load(open(str(_WORK / "panpath_anchor/linear/mg_mapping.json")))["mg_to_node"]


def count_reads(fq):
    n = 0
    with gzip.open(fq, "rt") as fh:
        for line in fh:
            if line.startswith("@"):
                n += 1
    return n


def parse_paf_ont(stdout, linear=False):
    best = {}
    for line in stdout.splitlines():
        p = line.split("\t")
        q = p[0]
        matches, blocklen = int(p[9]), int(p[10])
        if q not in best or matches > best[q][1]:
            best[q] = (p[5], matches, blocklen)
    reads = np.zeros(N_NODES, dtype=np.int32)
    ident = np.zeros(N_NODES, dtype=np.float32)
    mapped_q = 0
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
        mapped_q += 1
    mask = reads > 0
    ident[mask] /= reads[mask]
    return reads, ident, mapped_q


# ---------- train phenotype heads on full BV-BRC ----------
import csv
with open(BASE / "data/04_external/bvbrc/full_cohort.csv") as fh:
    tr_gids = [r["genome_id"] for r in csv.DictReader(fh)]
pheno = {}
with open(BASE / "data/04_external/bvbrc/phenotype_matrix.csv") as fh:
    for r in csv.DictReader(fh):
        pheno[r["genome_id"]] = r

Xg = np.zeros((len(tr_gids), N_NODES), dtype=np.uint8)
Xl = np.zeros((len(tr_gids), N_NODES), dtype=np.uint8)
for i, gid in enumerate(tr_gids):
    e = np.load(BASE / f"data/04_external/full_evidence/{gid}.npz")
    Xg[i] = (e["g_reads"] > 0).astype(np.uint8)
    Xl[i] = (e["l_reads"] > 0).astype(np.uint8)
print("training evidence loaded", flush=True)

heads = {ab: {} for ab in TARGET_ABS}
for ab in TARGET_ABS:
    y = np.array([pheno[g][ab].strip() for g in tr_gids])
    valid = np.isin(y, ["0", "1"])
    yv = y[valid].astype(int)
    for vname, X in [("graph", Xg[valid]), ("linear", Xl[valid])]:
        clf = LogisticRegression(max_iter=2000, class_weight="balanced", C=1.0)
        clf.fit(X, yv)
        heads[ab][vname] = clf
print("heads trained", flush=True)

# ---------- process each nanopore run ----------
records = []
pred_rows = []
for fq in sorted(FQDIR.glob("*.fastq.gz")):
    acc = fq.name.replace(".fastq.gz", "")
    n_in = count_reads(fq)
    gp = subprocess.run([MM, "-x", "map-ont", "-t", "8", "-N", "30",
                        "--secondary=yes", G_MMI, str(fq)], capture_output=True, text=True)
    lp = subprocess.run([MM, "-x", "map-ont", "-t", "8", "-N", "30",
                        "--secondary=yes", L_MMI, str(fq)], capture_output=True, text=True)
    gr, gi, gmap = parse_paf_ont(gp.stdout, linear=False)
    lr, li, lmap = parse_paf_ont(lp.stdout, linear=True)
    rec = {
        "run": acc, "input_reads": n_in,
        "graph_mapped_reads": gmap, "graph_nodes": int(np.count_nonzero(gr)),
        "graph_mean_ident": float(gi[gr > 0].mean()) if np.count_nonzero(gr) else 0.0,
        "linear_mapped_reads": lmap, "linear_nodes": int(np.count_nonzero(lr)),
        "linear_mean_ident": float(li[lr > 0].mean()) if np.count_nonzero(lr) else 0.0,
    }
    records.append(rec)

    xg_ext = (gr > 0).astype(np.uint8).reshape(1, -1)
    xl_ext = (lr > 0).astype(np.uint8).reshape(1, -1)
    for ab in TARGET_ABS:
        pred_rows.append({
            "run": acc, "antibiotic": ab,
            "graph_prob": float(heads[ab]["graph"].predict_proba(xg_ext)[0, 1]),
            "linear_prob": float(heads[ab]["linear"].predict_proba(xl_ext)[0, 1]),
        })
    print(f"done {acc}: in={n_in} g_nodes={rec['graph_nodes']} "
          f"ident={rec['graph_mean_ident']:.3f}", flush=True)

pd.DataFrame(records).to_csv(OUT / "nanopore_anchor_quality.csv", index=False)
pd.DataFrame(pred_rows).to_csv(OUT / "nanopore_predictions.csv", index=False)
with open(OUT / "nanopore_anchor_quality.json", "w") as fh:
    json.dump(records, fh, indent=2)

print("\n=== anchor quality ===")
print(pd.DataFrame(records).to_string(index=False))
