#!/usr/bin/env python3
import json
from pathlib import Path

d = json.load(open("/root/panpath_anchor/linear/mg_mapping.json"))
print("top keys:", list(d.keys()))
mg = d["mg_to_node"]
print("mg_to_node entries:", len(mg))
for k in list(mg.keys())[:3]:
    print(k, "->", mg[k])
