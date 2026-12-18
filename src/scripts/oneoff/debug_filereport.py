#!/usr/bin/env python3
import csv
import subprocess
from pathlib import Path

G = Path("/mnt/g/DoubaoData/chats/2026-12-17/PanPath")
sra_rows = list(csv.DictReader(open(G / "data/04_external/bvbrc/pilot_sra.csv")))
for r in sra_rows[:6]:
    run = r["sra_accession"]
    url = (f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={run}"
           "&result=read_run&fields=run_accession,fastq_ftp,fastq_bytes&format=tsv")
    out = subprocess.run(["curl", "-s", url], capture_output=True, text=True).stdout
    print(f"--- {run} ({r['genome_id']}) ---")
    print(out.strip()[:400])
    print()
