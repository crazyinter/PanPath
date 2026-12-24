# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import json
import numpy as np
BASE = str(_ROOT)
d = json.load(open(BASE + "/data/07_kpneumoniae/kp_cv_summary.json"))
keys = ["auroc", "auprc", "f1", "balacc"]
print(f"抗生素数 {len(d)}，总样本区间 {min(r['n'] for r in d)}–{max(r['n'] for r in d)}")
for v in ["graph", "linear"]:
    vals = {k: np.mean([r[f"{v}_{k}"] for r in d]) for k in keys}
    print(f"{v:7} " + " ".join(f"{k}={vals[k]:.3f}" for k in keys))
# 胜率
wins = sum(1 for r in d if r["graph_auprc"] > r["linear_auprc"])
print(f"AUPRC 图胜 {wins}/{len(d)}")
print("AUPRC 平均差:", np.mean([r["graph_auprc"] - r["linear_auprc"] for r in d]))
