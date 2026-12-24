#!/usr/bin/env python3
"""从 CARD 提取 gyrA/parC 等染色体突变型耐药基因的 variant 模型与位点。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[3])
# --- end portable project root ---

import json
from pathlib import Path

card = json.load(open(str(_ROOT / "data/04_external/card/card.json")))
aros = card["ARO"]

targets = ["gyrA", "parC", "gyrB", "parE"]
found = {}
for aro_id, entry in aros():
    name = entry.get("name", "")
    for t in targets:
        if name.lower() == t.lower() or name.lower().startswith(t.lower() + " "):
            found[t] = (aro_id, entry)

for t in targets:
    if t not in found:
        print(t, "not found by exact name")
        continue
    aro_id, entry = found[t]
    print(f"=== {t} (ARO {aro_id}) ===")
    print("name:", entry.get("name"))
    seq = entry.get("sequence", {})
    print("sequence keys:", list(seq.keys()) if isinstance(seq, dict) else type(seq))
    if isinstance(seq, dict):
        for k in list(seq.keys())[:3]:
            v = seq[k]
            print(f"  {k}: {str(v)[:80]}")
    print()

# 单独看 gyrA 的完整结构（含 model）
if "gyrA" in found:
    aro_id, entry = found["gyrA"]
    print("=== gyrA full keys ===")
    print(list(entry.keys()))
