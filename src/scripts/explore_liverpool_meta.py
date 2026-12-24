# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import pandas as pd

ROOT = str(_ROOT)

# our 33 antibiotics
cv = pd.read_csv(f"{ROOT}/data/05_results/wp4_full/full_grouped_cv.csv")
ours = sorted(cv["antibiotic"].unique())
print(f"=== OUR antibiotics ({len(ours)}) ===")
print(ours)

# Liverpool long format
liv = pd.read_csv(
    f"{ROOT}/data/06_external/liverpool/meta_data_bv_brc_format.txt", sep="\t"
)
print(f"\n=== Liverpool total rows={len(liv)}, unique genomes={liv.genome_id.nunique()} ===")
print("methods:", liv.laboratory_typing_method.value_counts().to_dict())

disk = liv[liv.laboratory_typing_method == "Disk diffusion"]
agar = liv[liv.laboratory_typing_method == "Agar dilution"]

print(f"\n=== DISK diffusion antibiotics ({disk.antibiotic.nunique()}) ===")
for ab, g in disk.groupby("antibiotic"):
    counts = g.resistant_phenotype.value_counts().to_dict()
    print(f"  {ab:35s} n={len(g):4d}  {counts}")

print(f"\n=== AGAR dilution (MIC) antibiotics ({agar.antibiotic.nunique()}) ===")
for ab, g in agar.groupby("antibiotic"):
    print(f"  {ab:35s} n={len(g):4d}  example={g.measurement.head(3).tolist()}")

# name overlap (lowercase normalized)
disk_names = set(disk.antibiotic.str.lower().unique())
our_set = set([a.lower() for a in ours])
print("\n=== exact lowercase overlap (disk) ===")
print(sorted(disk_names & our_set))
print("\n=== disk names NOT in our set ===")
print(sorted(disk_names - our_set))
