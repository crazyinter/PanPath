"""Convert Liverpool agar-dilution MICs to R/S using EUCAST v15.0 Enterobacterales breakpoints.

EUCAST convention: S if MIC <= s_cut, R if MIC > r_cut. Values strictly between
s_cut and r_cut (the ATU band) are excluded, matching the disk-diffusion analysis
where intermediate (I) isolates are dropped. Censored MICs (<x, >x) are handled
by interval logic; a censor whose interval cannot be resolved is excluded.
"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import json
import re

import pandas as pd

ROOT = str(_ROOT)
OUTDIR = f"{ROOT}/data/05_results/wp10_extension"

# EUCAST v15.0 Enterobacterales MIC breakpoints (mg/L): liverpool name -> (our column, S<=, R>)
BREAKPOINTS = {
    "amoxicillin": ("amoxicillin", 8.0, 8.0),
    "amoxicillin_clavulanic_acid": ("amoxycillin_clavulanic_acid", 8.0, 8.0),
    "cefepime": ("cefepime", 1.0, 4.0),
    "ceftazidime": ("ceftazidime", 1.0, 4.0),
    "chloramphenicol": ("chloramphenicol", 8.0, 8.0),
    "ciprofloxacin": ("ciprofloxacin", 0.25, 0.5),
    "gentamicin": ("gentamicin", 2.0, 2.0),
    "meropenem": ("meropenem", 2.0, 8.0),
}


def parse_mic(s):
    s = str(s).strip()
    if s.startswith("<"):
        return float(s[1:]), "<"
    if s.startswith(">"):
        return float(s[1:]), ">"
    return float(s), "="


def classify(mic_str, s_cut, r_cut):
    val, sign = parse_mic(mic_str)
    if sign == "=":
        if val <= s_cut:
            return 0
        if val > r_cut:
            return 1
        return None  # ATU band
    if sign == "<":  # true MIC < val
        return 0 if val <= s_cut else None
    # sign '>': true MIC > val
    return 1 if val >= r_cut else None


liv = pd.read_csv(
    f"{ROOT}/data/06_external/liverpool/meta_data_bv_brc_format.txt", sep="\t"
)
agar = liv[liv.laboratory_typing_method == "Agar dilution"].copy()

rows = []
summary = {}
for liv_name, (our_name, s_cut, r_cut) in BREAKPOINTS.items():
    g = agar[agar.antibiotic == liv_name]
    labels = g.measurement.apply(lambda m: classify(m, s_cut, r_cut))
    n_s = int((labels == 0).sum())
    n_r = int((labels == 1).sum())
    n_drop = int(labels.isna().sum())
    summary[liv_name] = {
        "our_column": our_name,
        "s_cut": s_cut,
        "r_cut": r_cut,
        "n_total": int(len(g)),
        "n_susceptible": n_s,
        "n_resistant": n_r,
        "n_excluded": n_drop,
        "resistance_rate": round(n_r / (n_r + n_s), 4) if (n_r + n_s) else None,
    }
    sub = g[["genome_id"]].copy()
    sub["antibiotic"] = liv_name
    sub["our_column"] = our_name
    sub["label"] = labels.values
    sub["mic"] = g.measurement.values
    rows.append(sub)

out = pd.concat(rows, ignore_index=True)
out = out.dropna(subset=["label"])
out["label"] = out.label.astype(int)
out.to_csv(f"{OUTDIR}/mic_rs_labels.csv", index=False)

with open(f"{OUTDIR}/mic_breakpoint_summary.json", "w") as fh:
    json.dump(summary, fh, indent=2)

print(f"{'antibiotic':<30}{'S<=':>6}{'R>':>6}{'n':>6}{'S':>6}{'R':>6}{'drop':>6}{'R-rate':>8}")
for k, v in summary.items():
    print(f"{k:<30}{v['s_cut']:>6}{v['r_cut']:>6}{v['n_total']:>6}"
          f"{v['n_susceptible']:>6}{v['n_resistant']:>6}{v['n_excluded']:>6}"
          f"{v['resistance_rate']:>8}")
print(f"\nSaved {len(out)} resolved R/S labels -> mic_rs_labels.csv")
