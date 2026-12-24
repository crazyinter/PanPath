#!/usr/bin/env python3
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[3])
# --- end portable project root ---

import json
from pathlib import Path

card = json.load(open(str(_ROOT / "data/04_external/card/card.json")))
print("top keys:", list(card.keys()))
for k in card.keys():
    v = card[k]
    print(k, type(v), len(v) if hasattr(v, "__len__") else "")
