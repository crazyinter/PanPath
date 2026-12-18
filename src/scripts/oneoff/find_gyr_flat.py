#!/usr/bin/env python3
import json
from collections import Counter
from pathlib import Path

card = json.load(open("/mnt/g/DoubaoData/chats/2026-12-17/PanPath/data/04_external/card/card.json"))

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
