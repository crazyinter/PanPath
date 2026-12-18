#!/usr/bin/env python3
"""全量 contig 并行提取 gyrA/parC/parE 耐药位点。"""
import csv
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from extract_mutations import read_fasta, extract_gene, SITES, REF_LEN, MUT  # noqa

fastadir = Path(sys.argv[1]); outcsv = Path(sys.argv[2])
refprot = {g: list(read_fasta(MUT / f"{g}_protein_sequence.fasta").values())[0]
           for g in REF_LEN}
files = sorted(fastadir.glob("*.fasta"))
fields = ["genome_id"] + [f"{g}_{s}" for g, ss in SITES.items() for s in ss]


def work(f):
    gid = f.stem
    genes = extract_gene(read_fasta(f), f)
    row = {"genome_id": gid}
    for gene, sites in SITES.items():
        prot = genes.get(gene, "")
        frame_ok = prot[:12] == refprot[gene][:12]
        for s in sites:
            row[f"{gene}_{s}"] = prot[s-1] if frame_ok and len(prot) >= s else "NA"
    return row


t0 = time.time(); rows = []
with ThreadPoolExecutor(max_workers=12) as pool:
    futs = {pool.submit(work, f): f for f in files}
    for k, fut in enumerate(as_completed(futs), 1):
        rows.append(fut.result())
        if k % 1000 == 0 or k == len(files):
            print(f"progress {k}/{len(files)} {time.time()-t0:.0f}s", flush=True)

rows.sort(key=lambda r: r["genome_id"])
with open(outcsv, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=fields); w.writeheader(); w.writerows(rows)
from collections import Counter
print(f"\ngenomes={len(rows)} elapsed={time.time()-t0:.0f}s")
for col in fields[1:]:
    print(col, dict(Counter(r[col] for r in rows)))
