#!/usr/bin/env python3
"""WP9 实验3：加密丰度梯度下检测限与表型正确率拐点的精细标定。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable project root ---

import csv
import json
import subprocess
from pathlib import Path

import numpy as np
from sklearn.linear_model import LogisticRegression

G = _ROOT
MS = G/"data/04_external/mock_species"
OUT = G/"data/05_results/wp9_robust"
WORK = (_WORK / "wp9_det")
WORK.mkdir(parents=True, exist_ok=True)
ROOT = (_WORK / "panpath_anchor")
WGSIM, MM = "/usr/bin/wgsim", "/root/miniforge3/envs/panpath-graph/bin/minimap2"
ECOLI_FA = G/"data/04_external/full_fasta/562.100023.fasta"
N_TOTAL, N_NODES, T = 1_000_000, 22319, 16
TRAIN_DEPTH, DET_LIMIT, R_PURE, ALPHA = 300_000, 0.003, 0.3636, 60.0
GRID = [0.005, 0.008, 0.012, 0.015, 0.02, 0.03, 0.04, 0.05]
ABS = ["ciprofloxacin", "ceftazidime", "gentamicin", "ampicillin",
       "trimethoprim/sulfamethoxazole", "meropenem"]
rng = np.random.default_rng(20261219)

bidx = np.load(G/"data/05_results/wp6_mock/background_node_index.npz")
bg_species, bg_ident, specific = bidx["bg_species"], bidx["bg_ident"], bidx["bg_species"] == 0
true_nodes = set(np.where(np.load(G/"data/04_external/mock_evidence/ecoli_1.npz")["g_reads"] > 0)[0])
background = sorted(p.stem for p in MS.glob("*.fasta"))

# 标准模型
with open(G/"data/04_external/bvbrc/full_cohort.csv") as fh:
    gids = [r["genome_id"] for r in csv.DictReader(fh)]
pheno = {}
with open(G/"data/04_external/bvbrc/phenotype_matrix.csv") as fh:
    for r in csv.DictReader(fh):
        pheno[r["genome_id"]] = r
Xg = np.zeros((len(gids), N_NODES), np.uint8)
for i, gid in enumerate(gids):
    Xg[i] = np.load(G/f"data/04_external/full_evidence/{gid}.npz")["g_reads"] > 0
models = {}
for ab in ABS:
    y = np.array([pheno[g][ab] for g in gids])
    valid = np.isin(y, ["0", "1"])
    models[ab] = LogisticRegression(max_iter=2000, class_weight="balanced").fit(
        Xg[valid], y[valid].astype(int))
print("models ready", flush=True)


def gen(fasta, n, out):
    subprocess.run([WGSIM, "-e", "0.01", "-d", "350", "-1", "150", "-2", "150",
                    "-N", str(n), str(fasta), str(out), "/dev/null"], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def aggregate(paf):
    best = {}
    for line in paf.splitlines():
        p = line.split("\t")
        q = p[0]
        matches = int(p[9])
        node = int(p[5].replace("node_", ""))
        if q not in best or matches > best[q][1]:
            best[q] = (node, matches)
    reads = np.zeros(N_NODES, np.int32)
    for node, _ in best.values():
        reads[node] += 1
    return reads


rows = []
for f in GRID:
    n_eco = round(N_TOTAL*f)
    n_bg = N_TOTAL-n_eco
    per = n_bg//len(background)
    parts = []
    pe = WORK/f"f{f}_eco.fastq"
    gen(ECOLI_FA, n_eco, pe)
    parts.append(pe)
    for k, s in enumerate(background):
        n = per + (n_bg-per*len(background) if k == 0 else 0)
        ps = WORK/f"f{f}_{k}.fastq"
        gen(MS/f"{s}.fasta", n, ps)
        parts.append(ps)
    merged = WORK/f"f{f}.fastq"
    with open(merged, "wb") as fh:
        for pth in parts:
            fh.write(pth.read_bytes()); pth.unlink()
    proc = subprocess.run([MM, "-t", str(T), "-N", "30", "--secondary=yes",
                           str(ROOT/"node_rep.mmi"), str(merged)],
                          capture_output=True, text=True)
    g_reads = aggregate(proc.stdout)
    merged.unlink()
    sp_reads = float(g_reads[specific].sum())
    f_est = min(sp_reads/N_TOTAL/R_PURE, 1.0)
    detected = f_est > DET_LIMIT
    hit = set(np.where(g_reads > 0)[0])
    prec = len(hit & true_nodes)/max(len(hit), 1)
    n_eco_est = max(f_est*N_TOTAL, 1)
    factor = min(TRAIN_DEPTH/n_eco_est, 1.0)
    norm = rng.binomial(g_reads, factor) if factor < 1 else g_reads
    x = (norm > 0).astype(np.uint8).reshape(1, -1)
    correct = 0
    for ab in ABS:
        p = float(models[ab].predict_proba(x)[0, 1])
        correct += int((p >= 0.5) == (pheno["562.100023"][ab] == "1")) if detected else 0
    rows.append({"fraction": f, "f_est": round(f_est, 5), "detected": detected,
                 "node_precision": round(prec, 4), "phenotype_correct": correct,
                 "phenotype_total": 6})
    print(f"f={f:.3f} f_est={f_est:.4f} det={detected} prec={prec:.3f} "
          f"pheno={correct}/6", flush=True)

json.dump(rows, open(OUT/"detection_limit.json", "w"), indent=2)
