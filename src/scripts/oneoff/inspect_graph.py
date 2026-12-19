#!/usr/bin/env python3
import torch
from pathlib import Path

BASE = Path("/mnt/g/DoubaoData/chats/2026-12-17/PanPath")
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
