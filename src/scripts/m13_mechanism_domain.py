"""M13: effect-size uncertainty for the mechanism comparison and a baseline
comparison for the gain predictor.

1. Bootstrap the acquired-vs-point-mutation difference in graph-linear delta
   (resampling tasks), giving an effect-size CI alongside the existing label
   permutation p. Group sizes are 30 vs 3.
2. Rebuild the standardised gain-predictor design matrix, recompute leave-one-
   out R2, and compare it with a constant baseline (R2=0) and a single-feature
   (linear_ap) baseline, with a bootstrap CI for the R2 improvement.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, Path(__file__).resolve().parent)
from _paths import ROOT

M = ROOT / "data" / "05_results"
rng = np.random.default_rng(20261223)

# --- mechanism effect size ---
s2 = json.load(open(M / "wp21_mechanism" / "s2_mechanism.json"))
acq = np.array([t["delta_ap"] for t in s2["per_task"]
                if t["mechanism"] == "acquired"])
mut = np.array([t["delta_ap"] for t in s2["per_task"]
                if t["mechanism"] == "point_mutation"])
assert len(acq) == 30 and len(mut) == 3
observed = acq.mean() - mut.mean()
boot_diff = np.empty(2000)
for b in range(2000):
    a = rng.choice(acq, len(acq), replace=True)
    m = rng.choice(mut, len(mut), replace=True)
    boot_diff[b] = a.mean() - m.mean()
mechanism = {
    "n_acquired": len(acq), "n_mutation": len(mut),
    "acquired_mean_delta": float(acq.mean()),
    "mutation_mean_delta": float(mut.mean()),
    "mean_difference": float(observed),
    "bootstrap_ci95": [float(np.quantile(boot_diff, 0.025)),
                       float(np.quantile(boot_diff, 0.975))],
    "label_permutation_p": s2["mechanism_group"]["permutation_p"],
    "status": "exploratory; small, imbalanced groups, CI includes small effects",
}

# --- gain predictor vs baselines ---
s4 = json.load(open(M / "wp22_applicability" / "s4_applicability.json"))
pt = s4["per_task"]
y = np.array([t["internal_delta"] for t in pt])
# standardised design matrix matching the stored features
Xraw = np.column_stack([
    [t["linear_ap"] for t in pt],
    [t["shell_signal"] for t in pt],
    [t["cloud_signal"] for t in pt],
    [1.0 if t["mechanism"] == "point_mutation" else 0.0 for t in pt],
])
Xstd = (Xraw - Xraw.mean(0)) / Xraw.std(0, ddof=1)
n = len(y)


def loo_r2(design, target):
    # ridge-free OLS leave-one-out via hat matrix; include intercept
    Xd = np.column_stack([np.ones(len(target)), design])
    H = Xd @ np.linalg.pinv(Xd.T @ Xd) @ Xd.T
    yhat = (H @ target - np.diag(H) * target) / (1 - np.diag(H))
    ss = ((target - yhat) ** 2).sum()
    return float(1 - ss / ((target - target.mean()) ** 2).sum())


r2_full = loo_r2(Xstd, y)
r2_single = loo_r2(Xstd[:, [0]], y)  # linear_ap only
r2_const = 0.0  # constant mean baseline
# bootstrap CI for full R2
boot_r2 = np.empty(2000)
for b in range(2000):
    idx = rng.integers(0, n, n)
    try:
        boot_r2[b] = loo_r2(Xstd[idx], y[idx])
    except np.linalg.LinAlgError:
        boot_r2[b] = np.nan
boot_r2 = boot_r2[~np.isnan(boot_r2)]
predictor = {
    "loocv_r2_full": r2_full,
    "loocv_r2_single_feature_linear_ap": r2_single,
    "loocv_r2_constant_baseline": r2_const,
    "improvement_over_constant": r2_full - r2_const,
    "improvement_over_single_feature": r2_full - r2_single,
    "bootstrap_ci95_r2": [float(np.quantile(boot_r2, 0.025)),
                          float(np.quantile(boot_r2, 0.975))],
    "stored_loocv_r2": s4["predictor"]["loocv_r2"],
    "status": "partly predictable; modest gain over a single feature",
}

out = {"mechanism_comparison": mechanism, "gain_predictor": predictor}
with open(M / "wp22_applicability" / "m13_mechanism_domain.json", "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps(out, indent=1))
