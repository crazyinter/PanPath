#!/usr/bin/env python3
"""WP15 批量查询 Liverpool BioSample 对应的真实 Illumina SRA run。

读 accession_mapping.csv 的 BioSample，分批调 ENA portal API，
汇总 run_accession、布局、reads 数与 fastq 下载路径，输出映射表。
"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
import json
import subprocess
import time
from urllib.parse import quote
from pathlib import Path

BASE = _ROOT
OUT = BASE / "data/06_external/liverpool/real_reads"
OUT.mkdir(parents=True, exist_ok=True)

samples = []
with open(BASE / "data/06_external/liverpool/accession/accession_mapping.csv") as fh:
    for r in csv.DictReader(fh):
        samples.append((r["Isolate"], r["Accession"]))

fields = "run_accession,sample_accession,library_layout,read_count,base_count," \
         "fastq_ftp,library_strategy,instrument_platform"
records = []
header = fields.split(",")
batch = 80
for i in range(0, len(samples), batch):
    chunk = samples[i:i + batch]
    acc = ",".join(a for _, a in chunk)
    q = quote(f"sample_accession IN ({acc})")
    url = (f"https://www.ebi.ac.uk/ena/portal/api/search?result=read_run"
           f"&query={q}&fields={fields}&format=tsv")
    out = subprocess.run(["curl", "-sL", url], capture_output=True, text=True)
    lines = out.stdout.strip().split("\n")
    for ln in lines:
        vals = ln.split("\t")
        if len(vals) == len(header) and vals[0] != "run_accession":
            records.append(dict(zip(header, vals)))
    print(f"queried {min(i+batch, len(samples))}/{len(samples)}, runs={len(records)}", flush=True)
    time.sleep(0.5)

# 关联 isolate
s2i = {a: iso for iso, a in samples}
for rec in records:
    rec["isolate"] = s2i.get(rec["sample_accession"], "")

with open(OUT / "ena_run_map.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["isolate"] + header)
    w.writeheader(); w.writerows(records)

paired = [r for r in records if r["library_layout"] == "PAIRED"
          and r["instrument_platform"] == "ILLUMINA"]
print(f"\ntotal runs={len(records)}, paired Illumina={len(paired)}")
print("sample:", json.dumps(paired[0], indent=2) if paired else "none")
