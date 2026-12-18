#!/usr/bin/env python3
import json
import subprocess

gids = ["562.100023", "562.100024", "562.100025"]
idlist = ",".join(f"%22{g}%22" for g in gids)
rql = f"in(genome_id,({idlist}))&limit(50)&select(genome_id,mlst,cgmlst_hc100,cgmlst_hc10)"
url = f"https://www.bv-brc.org/api/genome/?{rql}"
out = subprocess.run(["curl", "-s", url], capture_output=True, text=True).stdout
j = json.loads(out)
print("type:", type(j), "len:", len(j) if isinstance(j, list) else "-")
if isinstance(j, list):
    for r in j:
        print(r)
else:
    print(out[:500])
