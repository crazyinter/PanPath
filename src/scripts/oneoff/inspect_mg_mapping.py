#!/usr/bin/env python3
# --- portable work root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[3])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable work root ---

import json
from pathlib import Path

d = json.load(open(str(_WORK / "panpath_anchor/linear/mg_mapping.json")))
print("top keys:", list(d.keys()))
mg = d["mg_to_node"]
print("mg_to_node entries:", len(mg))
for k in list(mg.keys())[:3]:
    print(k, "->", mg[k])
