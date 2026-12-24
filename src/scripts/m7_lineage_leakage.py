"""M7: audit reference-cohort independence and lineage leakage.

Three components:
  1. Jaccard distance from every construction genome to the CV cohort, using
     presence vectors in the shared node space, with nearest-neighbour stats;
  2. per-fold ST counts and singleton ST counts from the frozen folds;
  3. lineage-controlled baselines under the frozen grouped CV: ST one-hot,
     core (persistent) PCA coordinates, shell-only, ST+shell and all nodes.
     The shell increment after controlling lineage is (ST+shell) - ST.
Mash is not installed; presence Jaccard is used as the genomic-distance proxy.
"""
import gzip
import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix, hstack as sp_hstack
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score
from joblib import Parallel, delayed

sys.path.insert(0, Path(__file__).resolve().parent)
from _paths import ROOT

N = 22319
N_PC = 30
EVID = ROOT / "data" / "04_external"
OOF = ROOT / "data" / "05_results" / "wp16_stats" / "frozen_oof"
OUT = ROOT / "data" / "05_results" / "wp22_applicability"

# --- cohort presence + ST ---
with open(EVID / "bvbrc" / "full_cohort.csv") as fh:
    all_gids = [r["genome_id"] for r in csv.DictReader(fh)]
gid_row = {g: i for i, g in enumerate(all_gids)}
X = np.zeros((len(all_gids), N), np.uint8)
for g in all_gids:
    e = np.load(EVID / f"full_evidence/{g}.npz")
    X[gid_row[g]] = (e["g_reads"] > 0).astype(np.uint8)
Xs = csr_matrix(X)
st_map = {}
with open(EVID / "bvbrc" / "full_mlst.csv") as fh:
    for r in csv.DictReader(fh):
        st_map[r["genome_id"]] = r["st"]

# node -> partition
node_part = {}
with gzip.open(ROOT / "data" / "03_processed" / "anchor_308" /
               "anchor_mapping.csv.gz", "rt") as fh:
    for r in csv.DictReader(fh):
        node_part[int(r["node"])] = r["partition"]
persistent_idx = np.array([n for n in range(N)
                           if node_part[n] == "persistent"])
shell_idx = np.array([n for n in range(N) if node_part[n] == "shell"])

# --- construction presence (308) ---
gset = {}
with gzip.open(ROOT / "data" / "03_processed" / "anchor_308" /
               "anchor_mapping.csv.gz", "rt") as fh:
    for r in csv.DictReader(fh):
        gset.setdefault(r["genome"], set()).add(int(r["node"]))
cgenomes = sorted(gset)
Xc = np.zeros((len(cgenomes), N), np.uint8)
for i, g in enumerate(cgenomes):
    Xc[i, list(gset[g])] = 1
Xcs = csr_matrix(Xc)

# --- Part 1: Jaccard distance construction vs cohort ---
inter = np.asarray((Xcs @ Xs.T).toarray(), dtype=float)
size_c = np.asarray(Xcs.sum(axis=1)).reshape(-1, 1)
size_h = np.asarray(Xs.sum(axis=1)).reshape(1, -1)
union = size_c + size_h - inter
jacc = 1 - inter / union
nn_dist = np.min(jacc, axis=1)
nn_idx = np.argmin(jacc, axis=1)
distance = {
    "metric": "presence Jaccard distance (1 - intersection/union)",
    "nearest_neighbour_distance": {
        "mean": float(nn_dist.mean()), "median": float(np.median(nn_dist)),
        "min": float(nn_dist.min()), "max": float(nn_dist.max()),
        "p05": float(np.quantile(nn_dist, 0.05)),
        "p95": float(np.quantile(nn_dist, 0.95))},
    "all_pair_distance_median": float(np.median(jacc)),
    "n_construction_within_0.05": int((nn_dist < 0.05).sum()),
    "n_construction_within_0.10": int((nn_dist < 0.10).sum()),
}
print("distance:", json.dumps(distance["nearest_neighbour_distance"], indent=1),
      flush=True)

# --- ST one-hot encoding over cohort ---
st_list = sorted(set(st_map.values()))
st_col = {s: i for i, s in enumerate(st_list)}
ST = np.zeros((len(all_gids), len(st_list)), np.uint8)
for g in all_gids:
    ST[gid_row[g], st_col[st_map[g]]] = 1
core = X[:, persistent_idx].astype(float)


def cv_with_features(Xsub_features, y, fold):
    oof = np.zeros(len(y))
    for fk in sorted(np.unique(fold)):
        tr, te = fold != fk, fold == fk
        clf = LogisticRegression(max_iter=2000, class_weight="balanced", C=1.0)
        clf.fit(Xsub_features[tr], y[tr])
        oof[te] = clf.predict_proba(Xsub_features[te])[:, 1]
    return float(average_precision_score(y, oof))


def run_task(fname):
    d = np.load(OOF / fname, allow_pickle=True)
    rows = np.array([gid_row[g] for g in d["gids"]])
    y, fold = d["y"].astype(int), d["fold"]
    gids_t = [d["gids"][i] for i in range(len(rows))]

    # feature blocks on this task's rows
    st_feat = csr_matrix(ST[rows])
    shell_feat = csr_matrix(Xs[rows][:, shell_idx])
    full_feat = csr_matrix(Xs[rows])
    # core PCA fit on training folds only
    core_sub = core[rows]
    pca_oof = np.zeros((len(rows), N_PC))
    for fk in sorted(np.unique(fold)):
        tr, te = fold != fk, fold == fk
        pca = PCA(n_components=N_PC, random_state=0)
        pca.fit(core_sub[tr])
        pca_oof[te] = pca.transform(core_sub[te])
    st_shell = sp_hstack([st_feat, shell_feat]).tocsr()

    ap = {
        "st_onehot": cv_with_features(st_feat, y, fold),
        "core_pca": cv_with_features(csr_matrix(pca_oof), y, fold),
        "shell_only": cv_with_features(shell_feat, y, fold),
        "st_plus_shell": cv_with_features(st_shell, y, fold),
        "all_nodes": cv_with_features(full_feat, y, fold),
    }
    ap["shell_increment_after_st"] = ap["st_plus_shell"] - ap["st_onehot"]

    # per-fold ST stats
    fold_stats = []
    for fk in sorted(np.unique(fold)):
        tr = fold != fk
        train_st = [st_map[gids_t[i]] for i in np.where(tr)[0]]
        counts = {}
        for s in train_st:
            counts[s] = counts.get(s, 0) + 1
        singletons = sum(1 for v in counts.values() if v == 1)
        fold_stats.append({"fold": int(fk), "n_train_st": len(counts),
                           "n_singleton_st": singletons})
    return {"antibiotic": str(d["antibiotic"]),
            "prevalence": float(y.mean()), "ap": ap,
            "fold_st_stats": fold_stats}


tasks = sorted(p.name for p in OOF.glob("*.npz"))
results = Parallel(n_jobs=8, verbose=5)(
    delayed(run_task)(f) for f in tasks)

macro = {k: float(np.mean([r["ap"][k] for r in results]))
         for k in ["st_onehot", "core_pca", "shell_only", "st_plus_shell",
                   "all_nodes", "shell_increment_after_st"]}
out = {"n_tasks": len(results), "distance_audit": distance,
           "macro_ap": macro, "per_task": results}
with open(OUT / "m7_lineage_leakage.json", "w") as fh:
    json.dump(out, fh, indent=2)
print("macro AP:", json.dumps(macro, indent=1))
print("wrote", OUT / "m7_lineage_leakage.json")
