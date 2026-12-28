#!/usr/bin/env python3
"""Build resumable sparse presence/partition caches for WP24 P0 experiments.

The original per-isolate NPZ evidence files are read once and packed into two
CSR matrices.  The cache is atomic: a completed meta JSON plus matching GID
counts is required before later scripts use it.
"""
from __future__ import annotations

import csv
import gzip
import json

import numpy as np
from scipy.sparse import csr_matrix, save_npz

from p0_common import (
    CACHE_DIR,
    EVID_DIR,
    ROOT,
    atomic_json,
    elapsed,
    gpu_info,
    load_cohort_gids,
    log,
    mark_done,
)

N_NODES = 22319


def build_partition() -> None:
    out = CACHE_DIR / "node_partition.npy"
    if out.exists():
        log("partition cache exists", "p0_0")
        return
    mapping = ROOT / "data" / "03_processed" / "anchor_308" / "anchor_mapping.csv.gz"
    part = np.empty(N_NODES, dtype="U16")
    seen = {}
    with gzip.open(mapping, "rt", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            node = int(row["node"])
            label = row["partition"]
            old = seen.get(node)
            if old is not None and old != label:
                raise ValueError(f"node {node} has partitions {old} and {label}")
            seen[node] = label
            part[node] = label
    missing = np.flatnonzero(part == "")
    if len(missing):
        part[missing] = "unmapped"
    tmp = out.with_suffix(".tmp.npy")
    np.save(tmp, part)
    tmp.replace(out)
    counts = {p: int((part == p).sum()) for p in sorted(np.unique(part))}
    atomic_json(CACHE_DIR / "node_partition_counts.json", counts)
    log(f"partition counts: {counts}", "p0_0")


def build_presence() -> None:
    graph_path = CACHE_DIR / "graph_presence.npz"
    linear_path = CACHE_DIR / "linear_presence.npz"
    gids_path = CACHE_DIR / "gids.json"
    meta_path = CACHE_DIR / "presence_meta.json"
    gids = load_cohort_gids()

    if graph_path.exists() and linear_path.exists() and meta_path.exists():
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
        if meta.get("n_genomes") == len(gids) and meta.get("n_nodes") == N_NODES:
            log(f"presence cache exists: {len(gids)} x {N_NODES}", "p0_0")
            return

    Xg = np.zeros((len(gids), N_NODES), dtype=np.uint8)
    Xl = np.zeros((len(gids), N_NODES), dtype=np.uint8)
    for i, gid in enumerate(gids):
        ev = np.load(EVID_DIR / f"full_evidence/{gid}.npz")
        Xg[i] = (ev["g_reads"] > 0).astype(np.uint8)
        Xl[i] = (ev["l_reads"] > 0).astype(np.uint8)
        if (i + 1) % 500 == 0 or i + 1 == len(gids):
            log(f"  packed {i + 1:,}/{len(gids):,} isolates ({elapsed()})", "p0_0")

    # Save sparse atomically via temporary file names.
    for X, final in [(Xg, graph_path), (Xl, linear_path)]:
        tmp = final.with_name(final.stem + ".tmp.npz")
        save_npz(tmp, csr_matrix(X), compressed=True)
        tmp.replace(final)

    gids_tmp = gids_path.with_suffix(".tmp.json")
    gids_tmp.write_text(json.dumps(gids), encoding="utf-8")
    gids_tmp.replace(gids_path)

    graph_prev = np.asarray(Xg.mean(axis=0)).ravel()
    linear_prev = np.asarray(Xl.mean(axis=0)).ravel()
    np.save(CACHE_DIR / "graph_prevalence.npy", graph_prev)
    np.save(CACHE_DIR / "linear_prevalence.npy", linear_prev)
    meta = {
        "n_genomes": len(gids),
        "n_nodes": N_NODES,
        "graph_nonzero": int(Xg.sum()),
        "linear_nonzero": int(Xl.sum()),
        "graph_active_nodes": int((graph_prev > 0).sum()),
        "linear_active_nodes": int((linear_prev > 0).sum()),
        "gpu": gpu_info(),
    }
    atomic_json(meta_path, meta)
    mark_done("p0_0_cache", "presence_and_partition", meta)
    log(f"cache complete: {meta}", "p0_0")


def main() -> None:
    log(f"GPU probe: {gpu_info()}", "p0_0")
    build_partition()
    build_presence()


if __name__ == "__main__":
    main()
