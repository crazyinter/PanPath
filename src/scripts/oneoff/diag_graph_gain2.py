#!/usr/bin/env python3
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[3])
# --- end portable project root ---

import csv
from pathlib import Path

import numpy as np
import torch
from scipy.sparse import csr_matrix, diags, eye
from sklearn.linear_model import LogisticRegression

BASE = _ROOT
N_NODES = 22319
N_SUB = 2000


def log(m):
    print(m, flush=True)


with open(BASE / "data/04_external/bvbrc/full_cohort.csv") as fh:
    all_gids = [r["genome_id"] for r in csv.DictReader(fh)]
gids = list(np.random.default_rng(20261219).choice(
    np.array(all_gids), N_SUB, replace=False))
Xg = np.zeros((N_SUB, N_NODES), np.uint8)
for i, gid in enumerate(gids):
    e = np.load(BASE / f"data/04_external/full_evidence/{gid}.npz")
    Xg[i] = (e["g_reads"] > 0).astype(np.uint8)
pyg = torch.load(BASE / "data/03_processed/pangenome_pyg_308.pt",
                 map_location="cpu", weights_only=False)
src = torch.cat([pyg.edge_index[0], pyg.edge_index[1]]).numpy()
dst = torch.cat([pyg.edge_index[1], pyg.edge_index[0]]).numpy()
A = csr_matrix((np.ones(len(src)), (src, dst)), shape=(N_NODES, N_NODES))
A = (A + eye(N_NODES)).tocsr()
deg = np.asarray(A.sum(axis=1)).ravel()
Ahat = (diags(1.0 / np.sqrt(deg)) @ A @ diags(1.0 / np.sqrt(deg))).tocsr()
Sg = csr_matrix(Xg)
G1 = Sg @ Ahat
G2 = G1 @ Ahat
log("base matrices ready")

# threshold
def threshold_sparse(M, thresh):
    M = csr_matrix(M)
    mask = np.abs(M.data) >= thresh
    M.data = M.data[mask]
    M.indices = M.indices[mask]
    M.eliminate_zeros()
    return M

T1 = threshold_sparse(G1, 0.01)
T2 = threshold_sparse(G2, 0.01)
log(f"thresholded: T1 nnz {T1.nnz}, T2 nnz {T2.nnz}")

# hstack keeping sparse (avoid toarray)
H1 = csr_matrix(np.hstack([Sg.toarray(), T1.toarray()]))
log("hstack hop1 done, shape " + str(H1.shape))
H2 = csr_matrix(np.hstack([Sg.toarray(), T1.toarray(), T2.toarray()]))
log("hstack hop2 done, shape " + str(H2.shape))

# quick LR on a synthetic binary target to test liblinear
y = np.random.randint(0, 2, N_SUB)
log("fitting LR on H2...")
clf = LogisticRegression(solver="liblinear", max_iter=800,
                         class_weight="balanced", C=1.0)
clf.fit(H2, y)
log("LR fit OK")
log("all diag2 passed")
