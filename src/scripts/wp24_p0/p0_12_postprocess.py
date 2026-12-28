#!/usr/bin/env python3
"""Post-process P0-12 strict KP metrics.

The main fold runner stores per-drug ST/singleton-cluster intervals.  This
helper adds a paired endpoint-resampling interval for the unweighted macro
mean and records the fold-specific reference construction counts.  It does
not pool ST bootstrap draws across drugs because each endpoint has a
different label mask and cluster composition.
"""
from __future__ import annotations

import csv
import json
import os
from pathlib import Path

import numpy as np

ROOT = Path(os.environ.get("PANPATH_ROOT") or Path(__file__).resolve().parents[3])
OUT = ROOT / "data" / "05_results" / "wp24_p0_controls" / "p0_12_kp_strict"
SEED = 2026122712
N_BOOT = 10000


def main() -> None:
    metrics_path = OUT / "p0_12_kp_strict_metrics.csv"
    with metrics_path.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        raise SystemExit("No P0-12 metric rows found")

    deltas = np.asarray([float(r["delta_ps_minus_p"]) for r in rows])
    rng = np.random.default_rng(SEED + 91000)
    boot_means = np.asarray([
        rng.choice(deltas, size=len(deltas), replace=True).mean()
        for _ in range(N_BOOT)
    ])
    ci = np.percentile(boot_means, [2.5, 97.5])

    references = []
    for k in range(5):
        p = OUT / "work" / f"fold_{k}" / "reference_done.json"
        if p.exists():
            q = json.loads(p.read_text(encoding="utf-8"))
            references.append({
                "fold": k,
                "n_families": q["n_families"],
                "partition_counts": q["partition_counts"],
            })

    endpoint_boot = {
        "method": "Paired endpoint bootstrap over ten drug-level PS-minus-P AP deltas; endpoints are resampled, not ST clusters.",
        "seed": SEED + 91000,
        "n_boot": N_BOOT,
        "n_endpoints": len(deltas),
        "macro_delta": float(deltas.mean()),
        "ci95": [float(ci[0]), float(ci[1])],
        "n_positive": int(np.sum(deltas > 0)),
        "per_drug_st_cluster_note": "See p0_12_kp_strict_metrics.csv for 2,000-draw ST/singleton cluster intervals within each drug.",
    }
    (OUT / "p0_12_endpoint_bootstrap.json").write_text(
        json.dumps(endpoint_boot, indent=2) + "\n", encoding="utf-8"
    )

    summary_path = OUT / "p0_12_kp_strict_summary.json"
    summary = json.loads(summary_path.read_text(encoding="utf-8")) if summary_path.exists() else {}
    summary.update({
        "status": "done",
        "n_antibiotics": len(rows),
        "macro_ap_ps": float(np.mean([float(r["ap_persistent_shell"]) for r in rows])),
        "macro_ap_persistent": float(np.mean([float(r["ap_persistent"]) for r in rows])),
        "macro_delta": float(deltas.mean()),
        "macro_endpoint_bootstrap_ci95": [float(ci[0]), float(ci[1])],
        "n_positive_endpoints": int(np.sum(deltas > 0)),
        "reference_folds": references,
        "note": "Strict fold-specific PPanGGOLiN rebuild; lineage-grouped folds; PS vs persistent comparison.",
    })
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(endpoint_boot, indent=2))


if __name__ == "__main__":
    main()
