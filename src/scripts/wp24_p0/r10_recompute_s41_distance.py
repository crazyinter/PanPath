#!/usr/bin/env python3
"""Recompute construction-to-cohort Jaccard distances with wide integers.

The historical m7 script multiplied uint8 sparse matrices.  SciPy's sparse
integer product can wrap accumulators for genomes sharing >255 nodes, so the
R10 audit casts binary matrices to float32 before multiplication and writes a
separate JSON rather than overwriting the historical result.
"""
from __future__ import annotations

import csv
import gzip
import json
import sys
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT / "src" / "scripts") not in sys.path:
    sys.path.insert(0, str(ROOT / "src" / "scripts"))

N_NODES = 22_319
EVID = ROOT / "data" / "04_external"
MAPPING = ROOT / "data" / "03_processed" / "anchor_308" / "anchor_mapping.csv.gz"
OUT_DIR = ROOT / "data" / "05_results" / "wp24_p0_controls" / "r10_primary_canonical"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def cohort_matrix() -> tuple[list[str], csr_matrix]:
    with open(EVID / "bvbrc" / "full_cohort.csv", newline="", encoding="utf-8") as fh:
        gids = [r["genome_id"] for r in csv.DictReader(fh)]
    gid_row = {g: i for i, g in enumerate(gids)}
    rows: list[int] = []
    cols: list[int] = []
    for g in gids:
        path = EVID / "full_evidence" / f"{g}.npz"
        with np.load(path) as z:
            hit = np.flatnonzero(z["g_reads"] > 0)
        rows.extend([gid_row[g]] * len(hit))
        cols.extend(hit.tolist())
    data = np.ones(len(rows), dtype=np.float32)
    mat = csr_matrix((data, (np.asarray(rows), np.asarray(cols))),
                     shape=(len(gids), N_NODES), dtype=np.float32)
    return gids, mat


def construction_matrix() -> tuple[list[str], csr_matrix]:
    gset: dict[str, set[int]] = {}
    with gzip.open(MAPPING, "rt", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            gset.setdefault(r["genome"], set()).add(int(r["node"]))
    genomes = sorted(gset)
    rows: list[int] = []
    cols: list[int] = []
    for i, g in enumerate(genomes):
        nodes = sorted(gset[g])
        rows.extend([i] * len(nodes))
        cols.extend(nodes)
    data = np.ones(len(rows), dtype=np.float32)
    mat = csr_matrix((data, (np.asarray(rows), np.asarray(cols))),
                     shape=(len(genomes), N_NODES), dtype=np.float32)
    return genomes, mat


def quantiles(x: np.ndarray) -> dict[str, float]:
    return {
        "mean": float(np.mean(x)),
        "median": float(np.median(x)),
        "min": float(np.min(x)),
        "max": float(np.max(x)),
        "p05": float(np.quantile(x, 0.05)),
        "p95": float(np.quantile(x, 0.95)),
    }


def main() -> None:
    cohort_ids, xh = cohort_matrix()
    construction_ids, xc = construction_matrix()
    intersections = np.asarray((xc @ xh.T).toarray(), dtype=np.float64)
    size_c = np.asarray(xc.sum(axis=1), dtype=np.float64).reshape(-1, 1)
    size_h = np.asarray(xh.sum(axis=1), dtype=np.float64).reshape(1, -1)
    union = size_c + size_h - intersections
    if np.any(union <= 0):
        raise RuntimeError("Zero-size presence vector encountered")
    jaccard_distance = 1.0 - intersections / union
    nn = np.min(jaccard_distance, axis=1)
    nn_idx = np.argmin(jaccard_distance, axis=1)
    result = {
        "metric": "presence Jaccard distance computed with float64 intersections",
        "n_cohort": len(cohort_ids),
        "n_construction": len(construction_ids),
        "nearest_neighbour_distance": quantiles(nn),
        "all_pair_distance_median": float(np.median(jaccard_distance)),
        "n_construction_within_0.05": int(np.sum(nn < 0.05)),
        "n_construction_within_0.10": int(np.sum(nn < 0.10)),
        "max_intersection": int(intersections.max()),
        "nearest_pairs": [
            {"construction_genome": construction_ids[i],
             "cohort_genome": cohort_ids[int(j)],
             "distance": float(nn[i]),
             "intersection": int(intersections[i, int(j)])}
            for i, j in enumerate(nn_idx)
        ],
        "historical_uint8_values_superseded": {
            "mean": 0.957, "median": 0.957, "min": 0.948,
            "max": 0.963, "p05": 0.953, "p95": 0.961,
            "all_pair_median": 0.986,
        },
    }
    out = OUT_DIR / "r10_s41_wide_integer_distance.json"
    tmp = out.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(result, indent=2), encoding="utf-8")
    tmp.replace(out)
    print(json.dumps({k: result[k] for k in (
        "n_cohort", "n_construction", "nearest_neighbour_distance",
        "all_pair_distance_median", "n_construction_within_0.05",
        "n_construction_within_0.10", "max_intersection")}, indent=2))
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
