#!/usr/bin/env python3
"""WP10 #3: decompose graph gain into coverage vs topology.

Precompute fixed graph-filter features (symmetric normalized adjacency):
- G0 = Xg            direct graph-node presence
- G1 = Xg @ A_hat    one-hop neighborhood smoothing
- G2 = G1 @ A_hat    two-hop smoothing
Then linear probes (per-antibiotic, grouped 5-fold CV):
1. linear_LR       linear-reference presence (limited coverage)
2. graph_direct_LR G0 (coverage gain, no topology)
3. graph_hop1_LR   [G0, G1]
4. graph_hop2_LR   [G0, G1, G2] (topology gain)

Decomposition:
- coverage gain = arm2 - arm1
- topology gain = arm4 - arm2 (hop1/hop2 incremental)
"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
import json
from pathlib import Path

import numpy as np
import torch
from scipy.sparse import csr_matrix, diags, eye, hstack
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold

BASE = _ROOT
OUT = BASE / "data/05_results/wp10_extension"
N_NODES = 22319
SUBSET = ["ampicillin", "ciprofloxacin", "gentamicin", "ceftazidime",
          "tetracycline", "trimethoprim", "imipenem", "meropenem"]
N_SUB = 2000
PROP_THRESHOLD = 0.01


def build_adj_scipy(edge_index, n):
    src = torch.cat([edge_index[0], edge_index[1]]).numpy()
    dst = torch.cat([edge_index[1], edge_index[0]]).numpy()
    A = csr_matrix((np.ones(len(src)), (src, dst)), shape=(n, n))
    A = (A + eye(n)).tocsr()
    deg = np.asarray(A.sum(axis=1)).ravel()
    dinv = diags(1.0 / np.sqrt(deg))
    return (dinv @ A @ dinv).tocsr()


def threshold_sparse(M, thresh):
    M = csr_matrix(M)
    M.data[np.abs(M.data) < thresh] = 0.0
    M.eliminate_zeros()
    return M


def lr_probe(X, y, splits):
    oof = np.zeros(len(y))
    for tr, te in splits:
        clf = LogisticRegression(solver="liblinear", max_iter=800,
                                 class_weight="balanced", C=1.0)
        clf.fit(X[tr], y[tr])
        oof[te] = clf.predict_proba(X[te])[:, 1]
    return oof


def main():
    with open(BASE / "data/04_external/bvbrc/full_cohort.csv") as fh:
        all_gids = [r["genome_id"] for r in csv.DictReader(fh)]
    rng0 = np.random.default_rng(20261219)
    gids = list(rng0.choice(np.array(all_gids), N_SUB, replace=False))
    pheno = {}
    with open(BASE / "data/04_external/bvbrc/phenotype_matrix.csv") as fh:
        for r in csv.DictReader(fh):
            pheno[r["genome_id"]] = r
    st_map = {}
    with open(BASE / "data/04_external/bvbrc/full_mlst.csv") as fh:
        for r in csv.DictReader(fh):
            st_map[r["genome_id"]] = r["st"]

    Xg = np.zeros((N_SUB, N_NODES), np.uint8)
    Xl = np.zeros((N_SUB, N_NODES), np.uint8)
    for i, gid in enumerate(gids):
        e = np.load(BASE / f"data/04_external/full_evidence/{gid}.npz")
        Xg[i] = (e["g_reads"] > 0).astype(np.uint8)
        Xl[i] = (e["l_reads"] > 0).astype(np.uint8)
    groups = np.array([st_map.get(g, "NA") if st_map.get(g, "NA") != "NA"
                       else f"NA_{g}" for g in gids])

    pyg = torch.load(BASE / "data/03_processed/pangenome_pyg_308.pt",
                     map_location="cpu", weights_only=False)
    Ahat = build_adj_scipy(pyg.edge_index, N_NODES)

    Sg = csr_matrix(Xg)
    Sl = csr_matrix(Xl)
    G1 = threshold_sparse(Sg @ Ahat, PROP_THRESHOLD)
    G2 = threshold_sparse(G1 @ Ahat, PROP_THRESHOLD)
    print(f"features: G0 nnz/row~{Sg.nnz/N_SUB:.0f} G1~{G1.nnz/N_SUB:.0f} "
          f"G2~{G2.nnz/N_SUB:.0f}", flush=True)

    arms = {
        "linear_LR": Sl,
        "graph_direct_LR": Sg,
        "graph_hop1_LR": hstack([Sg, G1], format="csr"),
        "graph_hop2_LR": hstack([Sg, G1, G2], format="csr"),
    }
    summary = {a: {} for a in arms}
    for ab in SUBSET:
        yall = np.array([pheno[g][ab].strip() for g in gids])
        valid = np.isin(yall, ["0", "1"])
        yv = yall[valid].astype(int)
        gv = groups[valid]
        splits = list(StratifiedGroupKFold(
            n_splits=5, shuffle=True, random_state=20261218).split(
            np.arange(len(yv)), yv, gv))
        for a, X in arms.items():
            p = lr_probe(X[valid], yv, splits)
            summary[a][ab] = {
                "auroc": float(roc_auc_score(yv, p)),
                "auprc": float(average_precision_score(yv, p))}
        print(f"{ab}: " + " | ".join(
            f"{a} {summary[a][ab]['auprc']:.3f}" for a in arms), flush=True)

    mean_auprc = {a: float(np.mean([summary[a][ab]["auprc"] for ab in SUBSET]))
                  for a in arms}
    decomposition = {
        "mean_auprc": mean_auprc,
        "coverage_gain_direct_minus_linear":
            mean_auprc["graph_direct_LR"] - mean_auprc["linear_LR"],
        "topology_gain_hop1_minus_direct":
            mean_auprc["graph_hop1_LR"] - mean_auprc["graph_direct_LR"],
        "topology_gain_hop2_minus_direct":
            mean_auprc["graph_hop2_LR"] - mean_auprc["graph_direct_LR"],
    }
    json.dump({"per_antibiotic": summary, "decomposition": decomposition},
              open(OUT / "graph_gain_decomposition.json", "w"), indent=2)
    print("\n", json.dumps(decomposition, indent=2))


if __name__ == "__main__":
    main()
