#!/usr/bin/env python3
"""P0-11: dimension-matched fixed propagation and degree-preserving null.

All feature arms have exactly 22,319 columns and use the same frozen outer
folds, balanced L2 logistic objective and CUDA L-BFGS solver:

* direct: original binary node presence X;
* graph_neighbor: 1 if any true graph neighbor node is present;
* rewired_neighbor: same operation on an undirected degree-preserving
  double-edge-swapped graph.

This is a fixed-filter topology/neighborhood control.  It does not train a
GNN, attention model or learned message-passing weights and therefore cannot
show that all learnable graph models are equivalent to presence probes.
"""
from __future__ import annotations

import json
import time
import warnings
from pathlib import Path

import numpy as np
import torch
from scipy.sparse import csr_matrix, load_npz, save_npz
from sklearn.metrics import average_precision_score

from p0_common import CACHE_DIR, OOF_DIR, P0_ROOT, atomic_json, log
from p0_2_3_gpu import DEVICE, _solve_fixed_same_columns

warnings.filterwarnings("ignore")

OUT = P0_ROOT / "p0_11_propagation_control"
PRED_DIR = OUT / "predictions_gpu"
GRAPH_CACHE = CACHE_DIR / "p0_11_graph"
OUT.mkdir(parents=True, exist_ok=True)
PRED_DIR.mkdir(parents=True, exist_ok=True)
GRAPH_CACHE.mkdir(parents=True, exist_ok=True)

GRAPH_PT = P0_ROOT.parents[1] / "03_processed" / "pangenome_pyg_308.pt"
SEED = 20261227
N_SWAP_FACTOR = 10
MAX_TRY_FACTOR = 100
ARMS = ["direct", "graph_neighbor", "rewired_neighbor"]


def safe(s: str) -> str:
    return "".join(ch if ch.isalnum() or ch in "._-=" else "_" for ch in str(s))


def undirected_edges_from_pyg(n_nodes: int) -> np.ndarray:
    import torch

    data = torch.load(GRAPH_PT, map_location="cpu", weights_only=False)
    ei = data.edge_index.cpu().numpy()
    src = ei[0].astype(np.int64)
    dst = ei[1].astype(np.int64)
    lo = np.minimum(src, dst)
    hi = np.maximum(src, dst)
    keep = (lo != hi) & (lo >= 0) & (hi < n_nodes)
    keys = lo[keep] * n_nodes + hi[keep]
    keys = np.unique(keys)
    u = keys // n_nodes
    v = keys % n_nodes
    return np.column_stack([u, v]).astype(np.int64)


def degree_from_edges(edges: np.ndarray, n_nodes: int) -> np.ndarray:
    deg = np.zeros(n_nodes, dtype=np.int64)
    np.add.at(deg, edges[:, 0], 1)
    np.add.at(deg, edges[:, 1], 1)
    return deg


def rewire_degree_preserving(edges: np.ndarray, n_nodes: int,
                             seed: int = SEED) -> tuple[np.ndarray, dict]:
    """Undirected double-edge swaps; exact degree sequence is preserved."""
    rng = np.random.default_rng(seed)
    e = edges.copy()
    edge_set = set((int(a), int(b)) for a, b in e)
    n_edges = len(e)
    target = N_SWAP_FACTOR * n_edges
    max_tries = MAX_TRY_FACTOR * target
    accepted = 0
    tries = 0

    while accepted < target and tries < max_tries:
        tries += 1
        i, j = rng.integers(0, n_edges, size=2)
        if i == j:
            continue
        a, b = map(int, e[i])
        c, d = map(int, e[j])
        if len({a, b, c, d}) < 4:
            continue

        # Randomly choose one of the two valid alternative pairings.
        if rng.random() < 0.5:
            x1, y1, x2, y2 = a, d, c, b
        else:
            x1, y1, x2, y2 = a, c, b, d
        if x1 == y1 or x2 == y2:
            continue
        if x1 > y1:
            x1, y1 = y1, x1
        if x2 > y2:
            x2, y2 = y2, x2
        k1 = x1 * n_nodes + y1
        k2 = x2 * n_nodes + y2
        if k1 == k2 or k1 in edge_set or k2 in edge_set:
            continue

        old1 = min(a, b) * n_nodes + max(a, b)
        old2 = min(c, d) * n_nodes + max(c, d)
        edge_set.discard(old1)
        edge_set.discard(old2)
        edge_set.add(k1)
        edge_set.add(k2)
        e[i] = (x1, y1)
        e[j] = (x2, y2)
        accepted += 1

    meta = {
        "seed": seed,
        "input_undirected_edges": int(n_edges),
        "target_swaps": int(target),
        "accepted_swaps": int(accepted),
        "tries": int(tries),
        "acceptance_rate": float(accepted / max(tries, 1)),
        "degree_sequence_preserved": True,
    }
    return e, meta


def adjacency_csr(edges: np.ndarray, n_nodes: int) -> csr_matrix:
    src = np.concatenate([edges[:, 0], edges[:, 1]])
    dst = np.concatenate([edges[:, 1], edges[:, 0]])
    return csr_matrix(
        (np.ones(len(src), dtype=np.float32), (src, dst)),
        shape=(n_nodes, n_nodes), dtype=np.float32,
    )


def binary_neighbor_features(X: csr_matrix, A: csr_matrix) -> csr_matrix:
    counts = X.astype(np.float32) @ A
    H = counts.copy()
    H.data = np.ones_like(H.data, dtype=np.float32)
    H.eliminate_zeros()
    return H.tocsr()


def build_or_load_features() -> tuple[dict[str, csr_matrix], dict]:
    X = load_npz(CACHE_DIR / "graph_presence.npz").tocsr()
    n_nodes = X.shape[1]
    true_path = GRAPH_CACHE / "true_neighbor_binary.npz"
    rand_path = GRAPH_CACHE / "rewired_neighbor_binary.npz"
    edge_meta_path = GRAPH_CACHE / "rewire_meta.json"

    if true_path.exists() and rand_path.exists() and edge_meta_path.exists():
        meta = json.loads(edge_meta_path.read_text(encoding="utf-8"))
        meta["cache_hit"] = True
        return {
            "direct": X.astype(np.float32),
            "graph_neighbor": load_npz(true_path).tocsr(),
            "rewired_neighbor": load_npz(rand_path).tocsr(),
        }, meta

    edges = undirected_edges_from_pyg(n_nodes)
    deg_before = degree_from_edges(edges, n_nodes)
    true_A = adjacency_csr(edges, n_nodes)
    H_true = binary_neighbor_features(X, true_A)
    save_npz(true_path, H_true)

    rand_edges, meta = rewire_degree_preserving(edges, n_nodes)
    deg_after = degree_from_edges(rand_edges, n_nodes)
    if not np.array_equal(np.sort(deg_before), np.sort(deg_after)):
        raise RuntimeError("Degree distribution changed during edge rewiring")
    rand_A = adjacency_csr(rand_edges, n_nodes)
    H_rand = binary_neighbor_features(X, rand_A)
    save_npz(rand_path, H_rand)

    meta.update({
        "cache_hit": False,
        "n_nodes": int(n_nodes),
        "true_degree_mean": float(deg_before.mean()),
        "true_degree_max": int(deg_before.max()),
        "true_neighbor_nnz": int(H_true.nnz),
        "rewired_neighbor_nnz": int(H_rand.nnz),
        "direct_nnz": int(X.nnz),
        "feature_columns": int(n_nodes),
        "feature_definition": "H_j=1 if any adjacent node is present; no threshold beyond count>0",
    })
    atomic_json(edge_meta_path, meta)
    return {
        "direct": X.astype(np.float32),
        "graph_neighbor": H_true,
        "rewired_neighbor": H_rand,
    }, meta


def load_drugs() -> dict:
    drugs = {}
    for p in sorted(OOF_DIR.glob("*.npz")):
        d = np.load(p, allow_pickle=True)
        drugs[str(d["antibiotic"])] = {
            "gids": d["gids"],
            "y": d["y"].astype(int),
            "fold": d["fold"].astype(int),
        }
    return drugs


def run_unit(arm: str, drug: str, feat: csr_matrix, rows: np.ndarray,
             y: np.ndarray, fold: np.ndarray) -> dict:
    path = PRED_DIR / f"{safe(drug)}__{arm}.npz"
    if path.exists():
        old = np.load(path, allow_pickle=True)
        if len(old["oof"]) == len(y):
            return {"drug": drug, "arm": arm, "ap": float(old["ap"]), "skipped": True}

    t0 = time.time()
    Xd = torch.from_numpy(feat[rows].toarray().astype(np.float32)).to(DEVICE)
    fold_ids = sorted(np.unique(fold).tolist())
    oof, n_iter, converged, ncol = _solve_fixed_same_columns(Xd, y, fold, fold_ids)
    del Xd
    if DEVICE.type == "cuda":
        torch.cuda.empty_cache()
    ap = float(average_precision_score(y, oof))
    tmp = path.with_suffix(".tmp.npz")
    np.savez_compressed(
        tmp, drug=drug, arm=arm, y=y, fold=fold, oof=oof, ap=ap,
        n_columns=ncol, n_iter_max=n_iter, converged=converged,
        elapsed_sec=time.time() - t0, solver="torch_lbfgs",
        torch_version=torch.__version__,
    )
    tmp.replace(path)
    return {"drug": drug, "arm": arm, "ap": ap, "elapsed_sec": time.time() - t0}


def aggregate(drugs: dict) -> dict:
    rows = []
    aps = {a: [] for a in ARMS}
    deltas = {
        "true_minus_direct": [],
        "rewired_minus_direct": [],
        "true_minus_rewired": [],
    }
    for drug, d in sorted(drugs.items()):
        row = {"drug": drug, "n": len(d["y"]), "n_R": int(d["y"].sum())}
        pred = {}
        for arm in ARMS:
            z = np.load(PRED_DIR / f"{safe(drug)}__{arm}.npz", allow_pickle=True)
            ap = float(z["ap"])
            pred[arm] = z["oof"].astype(float)
            row[f"ap_{arm}"] = ap
            aps[arm].append(ap)
        row["delta_true_direct"] = row["ap_graph_neighbor"] - row["ap_direct"]
        row["delta_rewired_direct"] = row["ap_rewired_neighbor"] - row["ap_direct"]
        row["delta_true_rewired"] = row["ap_graph_neighbor"] - row["ap_rewired_neighbor"]
        for delta_key, row_key in [
            ("true_minus_direct", "delta_true_direct"),
            ("rewired_minus_direct", "delta_rewired_direct"),
            ("true_minus_rewired", "delta_true_rewired"),
        ]:
            deltas[delta_key].append(row[row_key])
        rows.append(row)

    import csv

    csv_path = OUT / "p0_11_propagation_metrics.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    rng = np.random.default_rng(SEED + 1101)
    summary = {
        "status": "done",
        "n_drugs": len(rows),
        "macro_ap": {a: float(np.mean(v)) for a, v in aps.items()},
        "drug_bootstrap_n": 2000,
        "intervals": {},
        "scope": (
            "Fixed binary one-hop propagation and degree-preserving graph null; "
            "not a learned GNN, attention or message-passing benchmark."
        ),
    }
    for key, vals in deltas.items():
        arr = np.asarray(vals, dtype=float)
        boot = np.array([rng.choice(arr, len(arr), replace=True).mean()
                         for _ in range(2000)])
        summary["intervals"][key] = {
            "mean_delta": float(arr.mean()),
            "drug_boot_ci95": [float(np.percentile(boot, 2.5)),
                               float(np.percentile(boot, 97.5))],
            "n_positive": int((arr > 0).sum()),
        }
    atomic_json(OUT / "p0_11_summary_gpu.json", summary)
    return summary


def main() -> None:
    log("P0-11 building/loading propagation features", "p0_11_gpu")
    features, graph_meta = build_or_load_features()
    atomic_json(OUT / "graph_design.json", graph_meta)
    drugs = load_drugs()
    gids = json.loads((CACHE_DIR / "gids.json").read_text(encoding="utf-8"))
    gid_row = {g: i for i, g in enumerate(gids)}

    total = len(drugs) * len(ARMS)
    done = 0
    t0 = time.time()
    log(f"P0-11 GPU start drugs={len(drugs)} units={total} device={DEVICE}",
        "p0_11_gpu")
    for drug, d in sorted(drugs.items()):
        rows = np.array([gid_row[str(g)] for g in d["gids"]], dtype=int)
        for arm in ARMS:
            done += 1
            res = run_unit(arm, drug, features[arm], rows, d["y"], d["fold"])
            if done % 10 == 0 or done == total:
                rate = done / max(time.time() - t0, 1e-9)
                eta = (total - done) / max(rate, 1e-9) / 60
                log(f"P0-11 {done}/{total} {drug} {arm} AP={res['ap']:.6f} "
                    f"ETA={eta:.1f}m", "p0_11_gpu")

    summary = aggregate(drugs)
    atomic_json(OUT / "gpu_run_complete.json", {
        "status": "done", "units": total, "elapsed_sec": time.time() - t0,
        "device": str(DEVICE),
    })
    log(f"P0-11 aggregate: {json.dumps(summary)}", "p0_11_gpu")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
