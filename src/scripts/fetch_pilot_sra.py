#!/usr/bin/env python3
"""拉取 pilot 株的 SRA 登录号，供真实 reads 验证。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
import json
import subprocess
from pathlib import Path

G = _ROOT
with open(G / "data/04_external/bvbrc/pilot_cohort.csv") as fh:
    gids = [r["genome_id"] for r in csv.DictReader(fh)]

records = []
for i in range(0, len(gids), 50):
    batch = gids[i:i + 50]
    idlist = ",".join(f"%22{g}%22" for g in batch)
    rql = f"in(genome_id,({idlist}))&limit(50)&select(genome_id,sra_accession,genbank_accessions)"
    url = f"https://www.bv-brc.org/api/genome/?{rql}"
    out = subprocess.run(["curl", "-s", url], capture_output=True, text=True).stdout
    records.extend(json.loads(out))

with_sra = [r for r in records if r.get("sra_accession")]
print(f"total={len(records)} with SRA={len(with_sra)}")
with open(G / "data/04_external/bvbrc/pilot_sra.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["genome_id", "sra_accession"])
    w.writeheader()
    for r in with_sra:
        w.writerow({"genome_id": r["genome_id"], "sra_accession": r["sra_accession"]})

# 打印前几个，看 sra_accession 字段形态
for r in with_sra[:5]:
    print(r["genome_id"], "->", r["sra_accession"])
