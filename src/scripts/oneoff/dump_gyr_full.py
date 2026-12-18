#!/usr/bin/env python3
import json
from pathlib import Path

G = Path("/mnt/g/DoubaoData/chats/2026-12-17/PanPath")
card = json.load(open(G / "data/04_external/card/card.json"))
entry = next(e for e in card.values() if isinstance(e, dict)
             and e.get("ARO_accession") == "3003294")
print("model_sequences raw:")
print(json.dumps(entry.get("model_sequences"), indent=1)[:800])
print("\nfull entry (truncated values):")
for k, v in entry.items():
    print(k, "=", str(v)[:120])
