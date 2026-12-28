#!/usr/bin/env python3
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[3])
# --- end portable project root ---

import csv
import sys
from pathlib import Path

import numpy as np
import torch
from scipy.sparse import csr_matrix, diags, eye

BASE = _ROOT
N_NODES = 22319
N_SUB = 2000


def log(m):
    print(m, flush=True)


log("start")
with open(BASE / "data/04_external/bvbrc/full_cohort.csv") as fh:
    all_gids = [r["genome_id"] for r in csv.DictReader(fh)]
rng0 = np.random.default_rng(20261219)
gids = list(rng0.choice(np.array(all_gids), N_SUB, replace=False))
log("gids chosen")

Xg = np.zeros((N_SUB, N_NODES), np.uint8)
Xl = np.zeros((N_SUB, N_NODES), np.uint8)
for i, gid in enumerate(gids):
    e = np.load(BASE / f"data/04_external/full_evidence/{gid}.npz")
    Xg[i] = (e["g_reads"] > 0).astype(np.uint8)
    Xl[i] = (e["l_reads"] > 0).astype(np.uint8)
log("evidence loaded")

pyg = torch.load(BASE / "data/03_processed/pangenome_pyg_308.pt",
                 map_location="cpu", weights_only=False)
log("pyg loaded")

src = torch.cat([pyg.edge_index[0], pyg.edge_index[1]]).numpy()
dst = torch.cat([pyg.edge_index[1], pyg.edge_index[0]]).numpy()
A = csr_matrix((np.ones(len(src)), (src, dst)), shape=(N_NODES, N_NODES))
A = (A + eye(N_NODES)).tocsr()
deg = np.asarray(A.sum(axis=1)).ravel()
dinv = diags(1.0 / np.sqrt(deg))
Ahat = (dinv @ A @ dinv).tocsr()
log("Ahat built")

Sg = csr_matrix(Xg)
log("Sg built")
G1 = Sg @ Ahat
log("G1 computed, type " + str(type(G1)))
G2 = G1 @ Ahat
log("G2 computed")
log("diag done")
