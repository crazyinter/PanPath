# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import pandas as pd

ROOT = str(_ROOT)
cv = pd.read_csv(f"{ROOT}/data/05_results/wp4_full/full_grouped_cv.csv")
ours = sorted(cv.antibiotic.unique())
print(f"OUR {len(ours)} antibiotics:")
for i, a in enumerate(ours):
    print(f"  {i+1:2d}. {a}")
