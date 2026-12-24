#!/usr/bin/env python3
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[3])
# --- end portable project root ---

import json
from collections import Counter
from pathlib import Path

card = json.load(open(str(_ROOT / "data/04_external/card/card.json")))

names = []
for aro_id, entry in card.items():
    if isinstance(entry, dict):
        names.append((entry.get("ARO_accession", ""), entry.get("ARO_name", ""),
                      entry.get("model_type", "")))

print("model types:", Counter(n[2] for n in names))
print("\nnames containing gyr/parc/quinolone:")
for acc, name, mt in names:
    low = name.lower()
    if "gyr" in low or "parc" in low or "quinolone" in low:
        print(f"  {acc} | {name} | {mt}")
