#!/usr/bin/env python3
"""真实混合样本：双锚定 + DLE 归属 + 深度归一化表型推理（目标株真实 AST 可评估）。"""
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

P = _ROOT
ROOT = (_WORK / "panpath_anchor")
MIX = (_WORK / "real_mix")
W6 = P / "data/05_results/wp6_mock"
W6R = P / "data/05_results/wp6_real"
W6R.mkdir(parents=True, exist_ok=True)
MM = "/root/miniforge3/envs/panpath-graph/bin/minimap2"
ABS = ["ciprofloxacin", "ceftazidime", "gentamicin", "ampicillin",
       "trimethoprim/sulfamethoxazole", "meropenem"]
TRAIN_DEPTH = 300_000
R_PURE = 0.3636
DET_LIMIT = 0.003
T = 16
rng = np.random.default_rng(20261218)

mg_to_node = json.load(open(ROOT / "linear/mg_mapping.json"))["mg_to_node"]
bidx = np.load(W6 / "background_node_index.npz")
bg_species, bg_ident = bidx["bg_species"], bidx["bg_ident"]
specific = bg_species == 0
truth = json.load(open(MIX / "real_mix_truth.json"))


def run_minimap(mmi, fq):
    pr = subprocess.run([MM, "-t", str(T), "-N", "30", "--secondary=yes",
                        str(mmi), str(fq)], capture_output=True, text=True)
    if pr.returncode != 0:
        raise RuntimeError(pr.stderr[:200])
    return pr.stdout


def aggregate(paf, linear=False):
    best = {}
    for line in paf.splitlines():
        p = line.split("\t")
        q = p[0]
        matches, blocklen = int(p[9]), int(p[10])
        if linear:
            info = mg_to_node.get(p[5])
            if info is None:
                continue
            node = info["node"]
        else:
            node = int(p[5].replace("node_", ""))
        if q not in best or matches > best[q][1]:
            best[q] = (node, matches, blocklen)
    reads = np.zeros(22319, dtype=np.int32)
    ident = np.zeros(22319, dtype=np.float32)
    for node, matches, blocklen in best.values():
        reads[node] += 1
        ident[node] += matches / max(blocklen, 1)
    m = reads > 0
    ident[m] /= reads[m]
    return reads, ident


# 训练标准模型
with open(P / "data/04_external/bvbrc/full_cohort.csv") as fh:
    gids = [r["genome_id"] for r in csv.DictReader(fh)]
pheno = {}
with open(P / "data/04_external/bvbrc/phenotype_matrix.csv") as fh:
    for r in csv.DictReader(fh):
        pheno[r["genome_id"]] = r
Xg = np.zeros((len(gids), 22319), dtype=np.uint8)
for i, g in enumerate(gids):
    Xg[i] = (np.load(P / f"data/04_external/full_evidence/{g}.npz")["g_reads"] > 0)
models = {}
for ab in ABS:
    y = np.array([pheno[g][ab] for g in gids])
    valid = np.isin(y, ["0", "1"])
    models[ab] = LogisticRegression(max_iter=2000, class_weight="balanced").fit(
        Xg[valid], y[valid].astype(int))
true_labels = {ab: pheno["562.100023"][ab] for ab in ABS}
print("models ready; target AST:", {a: true_labels[a] for a in ABS}, flush=True)

results = []
for tag in sorted(truth, key=lambda t: -truth[t]["true_ecoli_fraction"]):
    total = truth[tag]["total"]
    fq = MIX / f"{tag}.fastq.gz"
    g_reads, g_ident = aggregate(run_minimap(ROOT / "node_rep.mmi", fq))
    l_reads, _ = aggregate(run_minimap(ROOT / "mg1655.mmi", fq), linear=True)
    hit = np.where(g_reads > 0)[0]

    sp_reads = float(np.sum(g_reads[specific]))
    f_est = min(sp_reads / total / R_PURE, 1.0)
    detected = f_est > DET_LIMIT

    q = np.zeros(22319)
    q[hit[specific[hit]]] = 0.97
    sh = hit[~specific[hit]]
    if len(sh):
        margin = g_ident[sh] - bg_ident[sh]
        q[sh] = np.clip(f_est + 0.5 * margin, 0, 0.99)

    n_eco = max(f_est * total, 1)
    factor = min(TRAIN_DEPTH / n_eco, 1.0)
    norm = rng.binomial(g_reads, factor) if factor < 1 else g_reads
    x = (norm > 0).astype(np.uint8).reshape(1, -1)

    per_ab = {}
    for ab in ABS:
        p = float(models[ab].predict_proba(x)[0, 1])
        tl = true_labels[ab]
        correct = int((p >= 0.5) == (tl == "1")) if detected else None
        per_ab[ab] = {"p": round(p, 3), "true": tl, "correct": correct}
    results.append({"sample": tag, "f_true": truth[tag]["true_ecoli_fraction"],
                    "f_est": round(f_est, 5), "detected": detected,
                    "graph_nodes": int(len(hit)),
                    "specific_nodes": int(specific[hit].sum()),
                    "linear_nodes": int((l_reads > 0).sum()),
                    "factor": round(float(factor), 4), "antibiotics": per_ab})

json.dump(results, open(W6R / "real_mix_analysis.json", "w"), indent=2)

print(f"\n{'sample':>14}{'f_true':>8}{'f_est':>8}{'gN':>6}{'lN':>6}  table")
for r in results:
    s = f"{r['sample']:>14}{r['f_true']:>8.3f}{r['f_est']:>8.4f}{r['graph_nodes']:>6}{r['linear_nodes']:>6}  "
    for ab in ABS:
        c = r["antibiotics"][ab]
        mk = ("✓" if c["correct"] else "✗") if c["correct"] is not None else "–"
        s += f"{ab[:5]}={c['p']:>5}{mk} "
    print(s)
judged = [c for r in results for c in r["antibiotics"].values() if c["correct"] is not None]
print(f"\n可归因表型正确率: {sum(c['correct'] for c in judged)}/{len(judged)}")
