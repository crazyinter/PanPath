#!/usr/bin/env python3
"""挑选并下载 mock 群落背景物种的高质量代表基因组。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import json
import subprocess
from pathlib import Path

OUT = (_ROOT / "data/04_external/mock_species")
OUT.mkdir(parents=True, exist_ok=True)

# taxon_id -> (短名, 预期物种名)
SPECIES = {
    573: ("Kpneumoniae", "Klebsiella pneumoniae"),
    584: ("Pmirabilis", "Proteus mirabilis"),
    550: ("Ecloacae", "Enterobacter cloacae"),
    28901: ("Salmonella", "Salmonella enterica"),
    615: ("Smarcescens", "Serratia marcescens"),
    818: ("Bfragilis", "Bacteroides fragilis"),
    216816: ("Blongum", "Bifidobacterium longum"),
    1351: ("Efaecalis", "Enterococcus faecalis"),
    1502: ("Cperfringens", "Clostridium perfringens"),
}


def curl(url):
    p = subprocess.run(["curl", "-sS", "--max-time", "180", url],
                       capture_output=True, text=True)
    return json.loads(p.stdout)


def pick(taxon):
    url = f"https://www.bv-brc.org/api/genome/?eq(taxon_id,{taxon})&limit(500)"
    rows = curl(url)
    good = [r for r in rows
            if float(r.get("checkm_completeness", 0)) >= 99
            and float(r.get("checkm_contamination", 99)) <= 1
            and int(r.get("contigs", 9999)) > 0]
    good.sort(key=lambda r: (-float(r["checkm_completeness"]),
                             float(r["checkm_contamination"]),
                             int(r["contigs"])))
    return good[0]


manifest = {}
for taxon, (short, expected) in SPECIES.items():
    r = pick(taxon)
    gid = r["genome_id"]
    seq_url = (f"https://www.bv-brc.org/api/genome_sequence/?eq(genome_id,{gid})"
               "&limit(10000)")
    fasta = curl(seq_url)
    fn = OUT / f"{short}.fasta"
    with open(fn, "w") as fh:
        fh.write(fasta if isinstance(fasta, str) else json.dumps(fasta))
    manifest[short] = {"genome_id": gid, "species": r["species"],
                       "contigs": r["contigs"], "length": r["genome_length"],
                       "completeness": r["checkm_completeness"]}
    print(f"{short:14s} {gid:12s} {r['species'][:32]:32s} contigs={r['contigs']}")

json.dump(manifest, open(OUT / "manifest.json", "w"), indent=2)
print("\nsaved manifest")
