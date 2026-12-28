"""M14: threshold recalibration, prior-shift correction, measured label-noise
mapping and calibration effects on rare endpoints.

All AP values are the stepwise average_precision_score (sklearn), not trapezoidal
integrals. Balanced class weights train the probe at an effective prior of 0.5,
so fixed 0.5 thresholds are not adapted to the external prevalence.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, Path(__file__).resolve().parent)
from _paths import ROOT

W = ROOT / "data" / "05_results" / "wp10_extension"
probs = json.load(open(W / "external_validation_probs.json"))
label_noise = json.load(open(W / "label_noise.json"))
calib = json.load(open(W / "calibration_analysis.json"))

# measured disk/MIC discordance (S14), authoritative
measured_discordance = {"AMC": 0.277, "MEM": 0.159}


def sens_spec_at(y, p, t):
    pred = p >= t
    tp = int(((pred == 1) & (y == 1)).sum())
    fn = int(((pred == 0) & (y == 1)).sum())
    fp = int(((pred == 1) & (y == 0)).sum())
    tn = int(((pred == 0) & (y == 0)).sum())
    sens = tp / (tp + fn) if tp + fn else 0.0
    spec = tn / (tn + fp) if tn + fp else 0.0
    return sens, spec


def prior_correct(p, p_tr, p_te):
    r = (p_te / p_tr) * p
    q = ((1 - p_te) / (1 - p_tr)) * (1 - p)
    return r / (r + q)


threshold_results = {}
for key, e in probs.items():
    if not key.endswith("graph"):
        continue
    y = np.array(e["y"])
    p = np.array(e["probs"])
    drug = key.split("|")[0]
    grid = np.unique(np.concatenate([[0.0, 0.5, 1.0],
                                     np.quantile(p, np.linspace(0, 1, 41))]))
    s05, sp05 = sens_spec_at(y, p, 0.5)
    # choose threshold giving at least 90% specificity with best sensitivity
    best = None
    for t in sorted(grid):
        s, sp = sens_spec_at(y, p, t)
        if sp >= 0.9 and (best is None or s > best[1]):
            best = (t, s, sp)
    # prior shift correction from training prior 0.5 to external prior
    p_te = y.mean()
    p_adj = prior_correct(p, 0.5, p_te)
    s_adj, sp_adj = sens_spec_at(y, p_adj, 0.5)
    threshold_results[drug] = {
        "n": len(y), "external_prevalence": float(p_te),
        "fixed_0.5": {"sensitivity": s05, "specificity": sp05},
        "threshold_for_90pct_specificity": None if best is None else {
            "threshold": float(best[0]), "sensitivity": best[1],
            "specificity": best[2]},
        "prior_shift_corrected_0.5": {"sensitivity": s_adj,
                                      "specificity": sp_adj},
    }

# --- map measured discordance onto the random-flip AP curve ---
rates = np.array([float(k) for k in label_noise])
aps = np.array([v["mean_auprc"] for k, v in label_noise.items()])
noise_mapping = {}
clean_ap = aps[rates == 0][0]
for name, d in measured_discordance.items():
    interp_ap = float(np.interp(d, rates, aps))
    noise_mapping[name] = {
        "measured_discordance": d,
        "interpolated_ap_from_random_flip_curve": interp_ap,
        "ap_drop": clean_ap - interp_ap,
        "note": ("random-flip curve is a lower-fidelity reference; measured "
                 "discordance is structured rather than uniformly random"),
    }

# --- calibration effect on rare endpoints ---
rare = {}
for ab in calib["per_antibiotic"]:
    g = calib["per_antibiotic"][ab]["graph"]
    rare[ab] = {m: g[m]["auprc"] for m in ("raw", "platt", "isotonic")}
mer = rare.get("meropenem", {})

out = {
    "ap_definition": "stepwise sklearn average_precision_score (not trapezoidal)",
    "class_weight_note": ("balanced weights set effective training prior to "
                          "0.5, shifting the probability scale relative to a "
                          "fixed 0.5 deployment threshold"),
    "threshold_analysis": threshold_results,
    "measured_noise_mapping": noise_mapping,
    "calibration_auprc_by_drug": rare,
    "meropenem_calibration": mer,
}
with open(W / "m14_threshold_calibration.json", "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps(out["threshold_analysis"], indent=1))
print("noise mapping:", json.dumps(noise_mapping, indent=1))
print("meropenem:", mer)
print("wrote", W / "m14_threshold_calibration.json")
