#!/usr/bin/env python3
import json
from pathlib import Path

card = json.load(open("/mnt/g/DoubaoData/chats/2026-12-17/PanPath/data/04_external/card/card.json"))
print("top keys:", list(card.keys()))
for k in card.keys():
    v = card[k]
    print(k, type(v), len(v) if hasattr(v, "__len__") else "")
