#!/usr/bin/env python3
"""分批拉取全量 9412 株的 Achtman MLST，供分组 CV。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
import json
import re
import subprocess
import time
from pathlib import Path

BASE = _ROOT
with open(BASE / "data/04_external/bvbrc/full_cohort.csv") as fh:
    gids = [r["genome_id"] for r in csv.DictReader(fh)]

out_csv = BASE / "data/04_external/bvbrc/full_mlst.csv"
done_map = {}
if out_csv.exists():
    with out_csv.open() as fh:
        for r in csv.DictReader(fh):
            done_map[r["genome_id"]] = r["st"]


def fetch_batch(batch, retries=4):
    idlist = ",".join(f"%22{g}%22" for g in batch)
    rql = f"in(genome_id,({idlist}))&limit(50)&select(genome_id,mlst)"
    url = f"https://www.bv-brc.org/api/genome/?{rql}"
    for attempt in range(retries):
        out = subprocess.run(["curl", "-sS", "--max-time", "60", url],
                             capture_output=True, text=True).stdout
        try:
            return json.loads(out)
        except json.JSONDecodeError:
            time.sleep(2 ** attempt)
    return []


rows = []
t0 = time.time()
for i in range(0, len(gids), 50):
    batch = [g for g in gids[i:i + 50] if g not in done_map]
    if not batch:
        continue
    recs = fetch_batch(batch)
    for r in recs:
        mlst = r.get("mlst", "") or ""
        m = re.search(r"\.(\d+)$", mlst)
        rows.append({"genome_id": r["genome_id"], "st": m.group(1) if m else "NA"})
    if (i // 50) % 20 == 0:
        print(f"requested up to {i+50}/{len(gids)} elapsed={time.time()-t0:.0f}s", flush=True)

# 合并已有
all_rows = list(done_map.items()) + [(r["genome_id"], r["st"]) for r in rows]
with out_csv.open("w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["genome_id", "st"])
    w.writerows(all_rows)
print(f"\nsaved {len(all_rows)} MLST records, time={time.time()-t0:.0f}s")
