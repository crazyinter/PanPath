#!/usr/bin/env python3
"""为 pilot 460 株批量生成标准化 R1 reads（wgsim），工作目录在 WSL 本地。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable project root ---

import csv
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

DIR = (_ROOT / "data/04_external/bvbrc")
FASTADIR = (_ROOT / "data/04_external/pilot_fasta")
WORK = (_WORK / "panpath_anchor/pilot")
N_PAIRS = 300000
WORKERS = 8

with (DIR / "pilot_cohort.csv").open() as fh:
    gids = [row["genome_id"] for row in csv.DictReader(fh)]
WORK.mkdir(parents=True, exist_ok=True)


def gen(gid, retries=4):
    gdir = WORK / gid
    gdir.mkdir(parents=True, exist_ok=True)
    r1 = gdir / "R1.fastq"
    if r1.exists() and r1.stat().st_size > 1_000_000:
        return gid, "cached"
    fasta = FASTADIR / f"{gid}.fasta"
    for attempt in range(retries):
        proc = subprocess.run(
            ["wgsim", "-e", "0.01", "-d", "350", "-1", "150", "-2", "150",
             "-N", str(N_PAIRS), str(fasta), str(r1), "/dev/null"],
            capture_output=True, text=True,
        )
        if proc.returncode == 0 and r1.exists() and r1.stat().st_size > 1_000_000:
            return gid, "ok"
        time.sleep(2 ** attempt)
    return gid, "FAILED"


results = []
with ThreadPoolExecutor(max_workers=WORKERS) as pool:
    futs = {pool.submit(gen, gid): gid for gid in gids}
    done = 0
    for fut in as_completed(futs):
        results.append(fut.result())
        done += 1
        if done % 50 == 0 or done == len(gids):
            print(f"progress {done}/{len(gids)}", flush=True)

failed = [r for r in results if r[1] == "FAILED"]
print(f"\ndone={len(results)} failed={len(failed)}")
for r in failed:
    print("FAILED:", r[0])
