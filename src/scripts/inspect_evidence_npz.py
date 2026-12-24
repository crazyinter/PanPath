# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import numpy as np

p = str(_ROOT / "data/04_external/full_evidence/562.100000.npz")
d = np.load(p)
print("keys:", list(d.keys()))
for k in d.keys():
    arr = d[k]
    print(f"\n[{k}] shape={arr.shape} dtype={arr.dtype}")
    if arr.ndim == 1:
        print("  first 10:", arr[:10])
        if arr.dtype in (np.float32, np.float64):
            print("  nonzero count:", np.count_nonzero(arr), "min/max:", arr.min(), arr.max())
        else:
            print("  unique sample:", np.unique(arr)[:10])
