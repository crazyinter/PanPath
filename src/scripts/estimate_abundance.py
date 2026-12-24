#!/usr/bin/env python3
"""用BASM校准后概率加权reads估计大肠杆菌相对丰度，与ground truth对比。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import json
from pathlib import Path

import numpy as np

P = _ROOT
W6 = P / "data/05_results/wp6_mock"
TRUTH = json.load(open(P / "data/04_external/mock_truth.json"))
probs = np.load(W6 / "basm_probabilities.npz")
TOTAL = 5_000_000

rows = []
for tag in sorted(TRUTH, key=lambda t: -TRUTH[t]["ecoli_fraction"]):
    d = np.load(P / f"data/04_external/mock_evidence/{tag}.npz")
    q = probs[tag]
    est_reads = float(np.sum(q * d["g_reads"]))
    est = est_reads / TOTAL
    true = TRUTH[tag]["ecoli_fraction"]
    err = est - true
    # 对数尺度误差（仅阳性）
    log_err = np.log10(est / true) if (est > 0 and true > 0) else None
    rows.append({"sample": tag, "true_fraction": true, "estimated": round(est, 5),
                 "abs_error": round(abs(err), 5), "log10_error":
                 round(log_err, 3) if log_err is not None else None})
    print(f"{tag:>14} true={true:<7} est={est:<9.5f} abs_err={abs(err):.5f}"
          + (f" log10_err={log_err:.3f}" if log_err is not None else ""))

json.dump(rows, open(W6 / "abundance_estimation.json", "w"), indent=2)
pos = [r for r in rows if r["true_fraction"] > 0 and r["log10_error"] is not None]
print(f"\n阳性样本 log10 误差中位={np.median([abs(r['log10_error']) for r in pos]):.3f} "
      f"(约 {10**np.median([abs(r['log10_error']) for r in pos]):.2f}倍偏差)")
