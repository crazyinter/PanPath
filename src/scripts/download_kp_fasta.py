#!/usr/bin/env python3
"""并行下载 355 株肺炎克雷伯菌基因组（BV-BRC genome_sequence）。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

BASE = _ROOT
OUTDIR = BASE / "data/07_kpneumoniae/fasta"
OUTDIR.mkdir(parents=True, exist_ok=True)
WORKERS = 12
URL_TMPL = ("https://www.bv-brc.org/api/genome_sequence/?eq(genome_id,{gid})"
            "&limit(10000)")

with open(BASE / "data/07_kpneumoniae/kp_cohort.csv") as fh:
    gids = [r["genome_id"] for r in csv.DictReader(fh)]


def download(gid, retries=5):
    out = OUTDIR / f"{gid}.fasta"
    if out.exists() and out.stat().st_size > 100000:
        return gid, "cached", out.stat().st_size
    url = URL_TMPL.format(gid=gid)
    for attempt in range(retries):
        proc = subprocess.run(
            ["curl", "-sS", "--max-time", "120", "-H",
             "Accept: application/dna+fasta", url, "-o", str(out)],
            capture_output=True, text=True,
        )
        if proc.returncode == 0 and out.exists() and out.stat().st_size > 100000:
            return gid, "ok", out.stat().st_size
        time.sleep(2 ** attempt)
    return gid, "FAILED", out.stat().st_size if out.exists() else 0


results = []
done = 0
t0 = time.time()
with ThreadPoolExecutor(max_workers=WORKERS) as pool:
    futures = {pool.submit(download, gid): gid for gid in gids}
    for fut in as_completed(futures):
        results.append(fut.result())
        done += 1
        if done % 50 == 0 or done == len(gids):
            print(f"progress {done}/{len(gids)} elapsed={time.time()-t0:.0f}s", flush=True)

failed = [r for r in results if r[1] == "FAILED"]
ok = [r for r in results if r[1] != "FAILED"]
print(f"\nsuccess={len(ok)} failed={len(failed)} "
      f"total={sum(r[2] for r in ok)/1e9:.2f} GB time={time.time()-t0:.0f}s")
for r in failed[:30]:
    print("FAILED:", r[0])
