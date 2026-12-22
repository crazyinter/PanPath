import json
from pathlib import Path
import numpy as np
from sklearn.metrics import average_precision_score

BASE = Path(r"G:\DoubaoData\chats\2026-12-17\PanPath")
oof = BASE / r"data\05_results\wp16_stats\frozen_oof"
rows = {}
for f in sorted(oof.glob("*.npz")):
    d = np.load(f)
    ab = str(d["antibiotic"]); y = d["y"].astype(int)
    rows[ab] = {"n": len(y), "n_R": int(y.sum()),
                "graph": average_precision_score(y, d["graph"]),
                "linear": average_precision_score(y, d["linear"])}
mg = np.mean([v["graph"] for v in rows.values()])
ml = np.mean([v["linear"] for v in rows.values()])
print("macro graph", round(mg, 5), "macro linear", round(ml, 5), "diff", round(mg-ml, 5))
for ab, v in rows.items():
    print(f"{ab:38s} n={v['n']:5d} R={v['n_R']:5d} g={v['graph']:.4f} l={v['linear']:.4f}")
with open(BASE / r"data\05_results\wp16_stats\r3_frozen_s1.json", "w", encoding="utf-8") as fh:
    json.dump({"macro_graph": mg, "macro_linear": ml, "rows": rows}, fh, indent=2)
