"""M16: harmonised benchmark table on identical data, folds and metric.

All methods use the same 2,000-isolate downsampled cohort, the same eight
antibiotics, one fixed grouped 5-fold split and stepwise AP, and require no
external binaries. Methods range from simple baselines to the flat presence
probe and fixed graph filters; n and the across-drug spread are reported so the
ordering is directly verifiable.
"""
import csv
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import torch
from scipy.sparse import csr_matrix, diags, eye, hstack
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score
from sklearn.model_selection import StratifiedGroupKFold

warnings.filterwarnings("ignore")
sys.path.insert(0, Path(__file__).resolve().parent)
from _paths import ROOT

BASE = ROOT
OUT = BASE / "data" / "05_results" / "wp10_extension"
N = 22319
DRUGS = ["ampicillin", "ciprofloxacin", "gentamicin", "ceftazidime",
         "tetracycline", "trimethoprim", "imipenem", "meropenem"]
NSUB = 2000

with open(BASE / "data/04_external/bvbrc/full_cohort.csv") as fh:
    all_gids = [r["genome_id"] for r in csv.DictReader(fh)]
gids = list(np.random.default_rng(20261219).choice(
    np.array(all_gids), NSUB, replace=False))
pheno = {}
with open(BASE / "data/04_external/bvbrc/phenotype_matrix.csv") as fh:
    for r in csv.DictReader(fh):
        pheno[r["genome_id"]] = r
st_map = {}
with open(BASE / "data/04_external/bvbrc/full_mlst.csv") as fh:
    for r in csv.DictReader(fh):
        st_map[r["genome_id"]] = r["st"]

Xg = np.zeros((NSUB, N), np.uint8)
Xl = np.zeros((NSUB, N), np.uint8)
for i, g in enumerate(gids):
    e = np.load(BASE / f"data/04_external/full_evidence/{g}.npz")
    Xg[i] = (e["g_reads"] > 0).astype(np.uint8)
    Xl[i] = (e["l_reads"] > 0).astype(np.uint8)
keep = (Xg.sum(0) >= 2) | (Xl.sum(0) >= 2)
groups = np.array([st_map.get(g, "NA") if st_map.get(g, "NA") != "NA"
                   else f"NA_{g}" for g in gids])

# adjacency for fixed filters
pyg = torch.load(BASE / "data/03_processed/pangenome_pyg_308.pt",
                 weights_only=False)
src = torch.cat([pyg.edge_index[0], pyg.edge_index[1]]).numpy()
dst = torch.cat([pyg.edge_index[1], pyg.edge_index[0]]).numpy()
A = csr_matrix((np.ones(len(src)), (src, dst)), shape=(N, N))
A = A + eye(N)
deg = np.asarray(A.sum(axis=1)).ravel()
Ahat = diags(1 / np.sqrt(deg)) @ A @ diags(1 / np.sqrt(deg))

Sg = csr_matrix(Xg)
Sl = csr_matrix(Xl)
G1 = csr_matrix(Sg @ Ahat)
G2 = csr_matrix(G1 @ Ahat)
# ST one-hot and core PCA blocks
st_levels = sorted(set(st_map.values()))
st_col = {s: i for i, s in enumerate(st_levels)}
ST = np.zeros((NSUB, len(st_levels)), np.uint8)
for i, g in enumerate(gids):
    ST[i, st_col[st_map[g]]] = 1
persistent_idx = np.where(np.asarray(Xg.sum(0) > 0),
                          np.arange(N), -1)
# derive persistent nodes from the pangenome partition via anchor mapping
import gzip
node_part = {}
with gzip.open(BASE / "data/03_processed/anchor_308/anchor_mapping.csv.gz",
               "rt") as fh:
    for r in csv.DictReader(fh):
        node_part[int(r["node"])] = r["partition"]
p_idx = np.array([n for n in range(N) if node_part[n] == "persistent"])
core = Xg[:, p_idx].astype(float)

METHODS = {
    "prevalence": None,
    "st_onehot": csr_matrix(ST),
    "linear_reference": Sl,
    "flat_full_presence": Sg,
    "fixed_filter_hop1": hstack([Sg, G1]),
    "fixed_filter_hop2": hstack([Sg, G1, G2]),
}


def cv_ap(design, y, splits):
    oof = np.zeros(len(y))
    for tr, te in splits:
        clf = LogisticRegression(max_iter=2000, class_weight="balanced", C=1.0)
        clf.fit(design[tr], y[tr])
        oof[te] = clf.predict_proba(design[te])[:, 1]
    return float(average_precision_score(y, oof))


table = {m: [] for m in METHODS}
table["core_pca"] = []
for drug in DRUGS:
    yall = np.array([pheno[g][drug].strip() for g in gids])
    valid = np.isin(yall, ["0", "1"])
    yv = yall[valid].astype(int)
    gv = groups[valid]
    splits = list(StratifiedGroupKFold(
        n_splits=5, shuffle=True, random_state=20261218).split(
        np.arange(len(yv)), yv, gv))
    table["prevalence"].append(float(yv.mean()))
    # core PCA with fold-internal fit
    oof_pc = np.zeros((len(yv), 30))
    for tr, te in splits:
        pca = PCA(n_components=30, random_state=0).fit(core[valid][tr])
        oof_pc[te] = pca.transform(core[valid][te])
    table["core_pca"].append(cv_ap(csr_matrix(oof_pc), yv, splits))
    for m in ["st_onehot", "linear_reference", "flat_full_presence",
              "fixed_filter_hop1", "fixed_filter_hop2"]:
        table[m].append(cv_ap(METHODS[m][valid], yv, splits))

summary = {}
for m, vals in table.items():
    arr = np.array(vals)
    summary[m] = {"mean_ap": float(arr.mean()),
                  "sd_across_drugs": float(arr.std(ddof=1)),
                  "min": float(arr.min()), "max": float(arr.max())}
out = {"n_isolates": NSUB, "n_drugs": len(DRUGS), "drugs": DRUGS,
       "split_seed": 20261218, "metric": "stepwise AP",
       "per_drug_ap": table, "summary": summary}
with open(OUT / "m16_harmonised_benchmark.json", "w") as fh:
    json.dump(out, fh, indent=2)
for m, s in summary.items():
    print(f"{m:22s} meanAP={s['mean_ap']:.4f} sd={s['sd_across_drugs']:.4f}")
print("wrote", OUT / "m16_harmonised_benchmark.json")
