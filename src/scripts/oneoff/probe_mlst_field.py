#!/usr/bin/env python3
import json
import subprocess

gid = "562.100023"
url = f"https://www.bv-brc.org/api/genome/{gid}"
out = subprocess.run(["curl", "-s", "-H", "Accept: application/json", url],
                     capture_output=True, text=True).stdout
rec = json.loads(out)
if isinstance(rec, list):
    rec = rec[0]
keys = sorted(rec.keys())
print("all fields containing mlst/st/phylogroup:")
for k in keys:
    kl = k.lower()
    if "mlst" in kl or "st" == kl or kl.endswith("_st") or "phylo" in kl or "serotype" in kl:
        print(f"  {k} = {rec[k]}")
print("\nall fields:")
print(keys)
