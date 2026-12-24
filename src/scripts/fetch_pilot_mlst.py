#!/usr/bin/env python3
"""分批拉取 pilot 460 株的 Achtman MLST 与 cgMLST 分组。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
import json
import re
import subprocess
from pathlib import Path

G = _ROOT
with open(G / "data/04_external/bvbrc/pilot_cohort.csv") as fh:
    gids = [r["genome_id"] for r in csv.DictReader(fh)]


def fetch_batch(batch):
    idlist = ",".join(f"%22{g}%22" for g in batch)
    rql = f"in(genome_id,({idlist}))&limit(50)&select(genome_id,mlst,cgmlst_hc100,cgmlst_hc10)"
    url = f"https://www.bv-brc.org/api/genome/?{rql}"
    out = subprocess.run(["curl", "-s", "-H", "Accept: application/json", url],
                         capture_output=True, text=True).stdout
    return json.loads(out)


records = []
for i in range(0, len(gids), 50):
    batch = gids[i:i + 50]
    recs = fetch_batch(batch)
    records.extend(recs)
    print(f"fetched {len(records)}", flush=True)

rows = []
for r in records:
    mlst = r.get("mlst", "") or ""
    m = re.search(r"\.(\d+)$", mlst)
    st = m.group(1) if m else "NA"
    rows.append({
        "genome_id": r["genome_id"],
        "mlst": mlst,
        "st": st,
        "cgmlst_hc100": r.get("cgmlst_hc100", ""),
        "cgmlst_hc10": r.get("cgmlst_hc10", ""),
    })

with open(G / "data/04_external/bvbrc/pilot_mlst.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

sts = [r["st"] for r in rows]
from collections import Counter
c = Counter(sts)
print(f"\ntotal={len(rows)} distinct ST={len(c)}")
print("top ST:", c.most_common(10))
print("NA count:", c.get('NA', 0))
