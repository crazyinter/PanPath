#!/usr/bin/env python3
from pathlib import Path
import numpy as np
base = Path("/root/panpath_anchor/pilot")
print("dirs:", len(list(base.iter_dirs())) if hasattr(base, "iter_dirs") else
      len([p for p in base.iterdir() if p.is_dir()]))
g = sorted(p.name for p in base.iterdir() if p.is_dir())[0]
print("sample gid:", g)
for fn in ["node_evidence_minimap.npz", "node_evidence_linear.npz"]:
    p = base / g / fn
    if not p.exists():
        print(fn, "missing"); continue
    d = np.load(p)
    print(f"--- {fn}")
    for k in d.keys():
        print(" ", k, d[k].shape, d[k].dtype)
