# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import pandas as pd

ROOT = str(_ROOT)
liv = pd.read_csv(
    f"{ROOT}/data/06_external/liverpool/meta_data_bv_brc_format.txt", sep="\t"
)

# our 33 antibiotics
cv = pd.read_csv(f"{ROOT}/data/05_results/wp4_full/full_grouped_cv.csv")
ours = set(cv.antibiotic.str.lower().unique())

agar = liv[liv.laboratory_typing_method == "Agar dilution"]
print(f"=== AGAR dilution: {agar.antibiotic.nunique()} antibiotics, rows={len(agar)} ===")
print("measurement units:", agar.measurement_unit.value_counts().to_dict())
print("columns:", list(agar.columns))

for ab, g in agar.groupby("antibiotic"):
    vals = sorted(g.measurement.astype(str).unique(), key=lambda s: (s.startswith(">"), s))
    match = "MATCH" if ab.lower() in ours else "no-match"
    print(f"\n[{match}] {ab}  n={len(g)}")
    print("   MIC values:", vals)
    print("   resistant_phenotype already present:",
          g.resistant_phenotype.value_counts(dropna=False).to_dict())
