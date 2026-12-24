#!/usr/bin/env python3
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[3])
# --- end portable project root ---

import csv
import subprocess
from pathlib import Path

G = _ROOT
sra_rows = list(csv.DictReader(open(G / "data/04_external/bvbrc/pilot_sra.csv")))
for r in sra_rows[:6]:
    run = r["sra_accession"]
    url = (f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={run}"
           "&result=read_run&fields=run_accession,fastq_ftp,fastq_bytes&format=tsv")
    out = subprocess.run(["curl", "-s", url], capture_output=True, text=True).stdout
    print(f"--- {run} ({r['genome_id']}) ---")
    print(out.strip()[:400])
    print()
