#!/usr/bin/env python3
"""COA feasibility diagnostics: quantify target clipping, allocation residual and
shared reads not assigned to the target. The allocation projects the requested
target onto the feasible box, so no problem is infeasible, but clipping leaves a
residual that this script records."""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import json
from pathlib import Path

import numpy as np

P = _ROOT
EV = P / "data/04_external/mock_evidence"
W6 = P / "data/05_results/wp6_mock"
W8 = P / "data/05_results/wp8_coa"
TRUTH = json.load(open(P / "data/04_external/mock_truth.json"))
bidx = np.load(W6 / "background_node_index.npz")
bg_species = bidx["bg_species"]
specific = bg_species == 0
order = sorted(TRUTH, key=lambda t: -TRUTH[t]["ecoli_fraction"])
TOTAL = 5_000_000
R_PURE = 0.3636
ALPHA = 60.0


def solve_allocation(c, s, lo, hi, target):
    raw_target = target
    clipped_target = min(max(target, float(np.sum(lo))), float(np.sum(hi)))
    clip = "none"
    if raw_target < float(np.sum(lo)):
        clip = "lower"
    elif raw_target > float(np.sum(hi)):
        clip = "upper"

    def t_of(lam):
        return np.clip(c - 0.5 * lam * s, lo, hi)

    lam_lo, lam_hi = -1e6, 1e6
    for _ in range(80):
        lam = 0.5 * (lam_lo + lam_hi)
        if np.sum(t_of(lam)) > clipped_target:
            lam_lo = lam
        else:
            lam_hi = lam
    t = t_of(0.5 * (lam_lo + lam_hi))
    return t, raw_target, clipped_target, clip


diag = []
for tag in order:
    d = np.load(EV / f"{tag}.npz")
    g_reads, g_ident = d["g_reads"], d["g_ident"]
    hit = np.where(g_reads > 0)[0]
    sp_reads = float(np.sum(g_reads[specific]))
    f_est = min(sp_reads / TOTAL / R_PURE, 1.0)

    sh = hit[~specific[hit]]
    r = g_reads[sh].astype(float)
    e = g_ident[sh]
    b = bidx["bg_ident"][sh]
    de, db = ALPHA * e, ALPHA * b
    mx = np.maximum(de, db)
    p_local = np.exp(de - mx) / (np.exp(de - mx) + np.exp(db - mx))

    c = r * p_local
    s = np.maximum(r, 1.0)
    raw_target = max(f_est * TOTAL - sp_reads, 0.0)
    lo = np.zeros_like(r)
    hi = r
    if len(sh):
        t, raw_t, clip_t, clip = solve_allocation(c, s, lo, hi, raw_target)
        allocated = float(np.sum(t))
        unassigned_nodes = int(np.sum(t <= 1e-9))
        unassigned_reads = float(np.sum(r[t <= 1e-9]))
        residual = float(raw_t - allocated)
    else:
        raw_t, clip_t, clip = raw_target, 0.0, "none"
        allocated, unassigned_nodes, unassigned_reads, residual = 0.0, 0, 0.0, raw_target

    diag.append({
        "sample": tag,
        "shared_nodes": int(len(sh)),
        "raw_target_reads": round(raw_t, 1),
        "feasible_lower": 0.0,
        "feasible_upper": round(float(np.sum(hi)), 1),
        "clipping": clip,
        "allocated_reads": round(allocated, 1),
        "residual_reads": round(residual, 1),
        "residual_fraction_of_raw": round(residual / max(raw_t, 1e-9), 4),
        "shared_nodes_zero_to_target": unassigned_nodes,
        "shared_reads_zero_to_target": round(unassigned_reads, 1),
    })

json.dump(diag, open(W8 / "coa_diagnostics.json", "w"), indent=2)
n_clip = sum(1 for x in diag if x["clipping"] != "none")
print(f"samples={len(diag)} infeasible=0 clipped={n_clip}")
for x in diag:
    print(x["sample"], x["clipping"], "resid", x["residual_reads"],
          "zeroNodes", x["shared_nodes_zero_to_target"])
