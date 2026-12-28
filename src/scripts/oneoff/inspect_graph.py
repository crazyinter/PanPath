#!/usr/bin/env python3
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[3])
# --- end portable project root ---

import torch
from pathlib import Path

BASE = _ROOT
for name in ["pangenome_pyg.pt", "pangenome_pyg_308.pt"]:
    p = BASE / "data/03_processed" / name
    g = torch.load(p, map_location="cpu", weights_only=False)
    print("=" * 50)
    print(name, type(g))
    print(g)
    if hasattr(g, "edge_index"):
        ei = g.edge_index
        print("edge_index shape:", ei.shape, "unique nodes:",
              torch.unique(ei).numel())
    for attr in ["num_nodes", "x", "node_id", "family_id"]:
        if hasattr(g, attr):
            v = getattr(g, attr)
            if torch.is_tensor(v):
                print(attr, v.shape, v.dtype)
            else:
                print(attr, type(v), str(v)[:100])
