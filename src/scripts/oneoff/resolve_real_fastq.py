#!/usr/bin/env python3
"""选定 6 株，解析 ENA fastq 地址，下载真实 R1 并锚定对照。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[3])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable project root ---

import csv
import subprocess
from pathlib import Path

G = _ROOT
ROOT = (_WORK / "panpath_anchor")
REAL = ROOT / "real_reads"
REAL.mkdir(exist_ok=True)

sra_rows = list(csv.DictReader(open(G / "data/04_external/bvbrc/pilot_sra.csv")))
chosen = sra_rows[:6]

for r in chosen:
    run = r["sra_accession"]
    url = (f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={run}"
           "&result=read_run&fields=run_accession,fastq_ftp,fastq_bytes,library_layout"
           "&format=tsv")
    out = subprocess.run(["curl", "-s", url], capture_output=True, text=True).stdout
    lines = out.strip().split("\n")
    if len(lines) < 2:
        print(run, "no filereport:", out[:100])
        continue
    data = lines[1].split("\t")
    ftps = data[1].split(";")
    sizes = data[2].split(";")
    r1 = [f for f in ftps if f.endswith("_1.fastq.gz")]
    if not r1:
        r1 = [ftps[0]]
    print(run, "layout:", data[3], "R1:", r1[0], f"({int(sizes[0])//1024//1024} MB)")
