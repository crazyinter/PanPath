#!/usr/bin/env python3
import csv
from pathlib import Path

import numpy as np
import torch
from scipy.sparse import csr_matrix, diags, eye

BASE = Path("/mnt/g/DoubaoData/chats/2026-12-17/PanPath")
with open(BASE / "data/04_external/bvbrc/full_cohort.csv") as fh:
    all_gids = [r["genome_id"] for r in csv.DictReader(fh)]
gids = list(np.random.default_rng(20261219).choice(
    np.array(all_gids), 2000, replace=False))
Xg = np.zeros((2000, 22319), np.uint8)
for i, gid in enumerate(gids):
    e = np.load(BASE / f"data/04_external/full_evidence/{gid}.npz")
    Xg[i] = (e["g_reads"] > 0).astype(np.uint8)
pyg = torch.load(BASE / "data/03_processed/pangenome_pyg_308.pt",
                 map_location="cpu", weights_only=False)
src = torch.cat([pyg.edge_index[0], pyg.edge_index[1]]).numpy()
dst = torch.cat([pyg.edge_index[1], pyg.edge_index[0]]).numpy()
A = csr_matrix((np.ones(len(src)), (src, dst)), shape=(22319, 22319))
A = (A + eye(22319)).tocsr()
deg = np.asarray(A.sum(axis=1)).ravel()
Ahat = (diags(1.0 / np.sqrt(deg)) @ A @ diags(1.0 / np.sqrt(deg))).tocsr()
Sg = csr_matrix(Xg)
G1 = Sg @ Ahat
G2 = G1 @ Ahat
print("Sg nnz/row:", Sg.nnz / 2000)
print("G1 nnz/row:", G1.nnz / 2000, "density:", G1.nnz / G1.shape[1] / 2000)
print("G2 nnz/row:", G2.nnz / 2000, "density:", G2.nnz / G2.shape[1] / 2000)
