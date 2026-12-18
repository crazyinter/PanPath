#!/usr/bin/env python3
import json
from pathlib import Path

card = json.load(open("/mnt/g/DoubaoData/chats/2026-12-17/PanPath/data/04_external/card/card.json"))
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
