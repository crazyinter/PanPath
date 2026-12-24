#!/usr/bin/env python3
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[3])
# --- end portable project root ---

import json
from pathlib import Path

G = _ROOT
card = json.load(open(G / "data/04_external/card/card.json"))
entry = next(e for e in card.values() if isinstance(e, dict)
             and e.get("ARO_accession") == "3003294")
print("model_sequences raw:")
print(json.dumps(entry.get("model_sequences"), indent=1)[:800])
print("\nfull entry (truncated values):")
for k, v in entry.items():
    print(k, "=", str(v)[:120])
