#!/usr/bin/env python3
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[3])
# --- end portable project root ---

import json
from pathlib import Path

card = json.load(open(str(_ROOT / "data/04_external/card/card.json")))
targets = {"3003294": "gyrA", "3003308": "parC", "3003316": "parE"}

for acc, label in targets.items():
    entry = next(e for e in card.values() if isinstance(e, dict)
                 and e.get("ARO_accession") == acc)
    print(f"========== {label} ({acc}) ==========")
    mp = entry.get("model_param")
    print("model_param type:", type(mp))
    print(json.dumps(mp, indent=1)[:1500])
    ms = entry.get("model_sequences", {})
    for k, v in ms.items():
        seq = v.get("sequence", {})
        for stype, s in seq.items():
            print(f"  {stype} len={len(s)}")
    print()
