#!/usr/bin/env python3
"""Benchmark/validate a CUDA LBFGS logistic probe against sklearn.

This is used only when torch+CUD A is available.  The objective mirrors
sklearn LogisticRegression(C=1, class_weight='balanced', l2):
    0.5 * ||coef||_2^2 + C * sum_i w_i * logistic_loss_i
with the intercept left unpenalized.
"""
from __future__ import annotations

import time

import numpy as np
import torch
from scipy.sparse import load_npz
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score

from p0_common import CACHE_DIR, OOF_DIR

DEVICE = torch.device("cuda" if torch.cuda.is_available() else "cpu")


def gpu_fit_predict(Xtr, ytr, Xte, max_iter=1000):
    # Sparse CSR -> dense mini-batch is acceptable for k <= ~9k and n <= ~8k.
    Xt = torch.from_numpy(Xtr.toarray().astype(np.float32)).to(DEVICE)
    yt = torch.from_numpy(ytr.astype(np.float32)).to(DEVICE)
    Xq = torch.from_numpy(Xte.toarray().astype(np.float32)).to(DEVICE)

    n0 = max((ytr == 0).sum(), 1)
    n1 = max((ytr == 1).sum(), 1)
    w = torch.where(yt == 1, len(ytr) / (2 * n1), len(ytr) / (2 * n0))

    coef = torch.zeros(Xt.shape[1], device=DEVICE, requires_grad=True)
    intercept = torch.zeros(1, device=DEVICE, requires_grad=True)
    opt = torch.optim.LBFGS(
        [coef, intercept], lr=1.0, max_iter=max_iter,
        history_size=50, line_search_fn="strong_wolfe",
        tolerance_grad=1e-7, tolerance_change=1e-9,
    )

    def closure():
        opt.zero_grad(set_to_none=True)
        logits = Xt @ coef + intercept
        bce = torch.nn.functional.binary_cross_entropy_with_logits(
            logits, yt, reduction="none")
        loss = 0.5 * coef.pow(2).sum() + (w * bce).sum()
        loss.backward()
        return loss

    t0 = time.time()
    loss = opt.step(closure)
    torch.cuda.synchronize() if DEVICE.type == "cuda" else None
    fit_sec = time.time() - t0
    with torch.no_grad():
        p = torch.sigmoid(Xq @ coef + intercept).cpu().numpy()
    return p, fit_sec, float(loss.detach().cpu())


def main():
    X = load_npz(CACHE_DIR / "graph_presence.npz").tocsr()
    npz = sorted(OOF_DIR.glob("*clavulanic*"))[0]
    d = np.load(npz, allow_pickle=True)
    gids = d["gids"]
    import json
    all_gids = json.loads((CACHE_DIR / "gids.json").read_text())
    row = {g: i for i, g in enumerate(all_gids)}
    rows = np.array([row[str(g)] for g in gids])
    y, fold = d["y"].astype(int), d["fold"].astype(int)
    rng = np.random.default_rng(1)
    cols = rng.choice(X.shape[1], 4128, replace=False)
    fk = 0
    tr, te = fold != fk, fold == fk

    t0 = time.time()
    sk = LogisticRegression(C=1.0, class_weight="balanced", max_iter=2000)
    sk.fit(X[rows[tr]][:, cols], y[tr])
    p_sk = sk.predict_proba(X[rows[te]][:, cols])[:, 1]
    sk_sec = time.time() - t0

    p_gpu, gpu_sec, loss = gpu_fit_predict(
        X[rows[tr]][:, cols], y[tr], X[rows[te]][:, cols])

    print("device", DEVICE)
    print(f"sklearn sec={sk_sec:.2f} AP={average_precision_score(y[te], p_sk):.6f}")
    print(f"gpu     sec={gpu_sec:.2f} AP={average_precision_score(y[te], p_gpu):.6f} loss={loss:.1f}")
    print("prob corr", np.corrcoef(p_sk, p_gpu)[0, 1])
    print("mean abs prob diff", np.mean(np.abs(p_sk - p_gpu)))
    print("max abs prob diff", np.max(np.abs(p_sk - p_gpu)))


if __name__ == "__main__":
    main()
