#!/usr/bin/env python3
"""Per-fold anchor preprocessing for the fully inductive S. aureus analysis.

Identical logic to build_sa_anchor.py but with all paths passed as arguments,
so each training fold gets its own node numbering, representative sequences and
partition labels derived only from that fold's training genomes.

Usage:
    build_sa_anchor_perfold.py <ppanggolin_run_dir> <fasta_dir> <out_anchor_dir>
"""
import csv
import gzip
import json
import sys
from pathlib import Path

RUN = Path(sys.argv[1])
FASTA_DIR = Path(sys.argv[2])
OUT = Path(sys.argv[3])
OUT.mkdir(parents=True, exist_ok=True)

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s):
    return s.translate(COMP)[::-1]


def load_fasta(path):
    seqs, name, buf = {}, None, []
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


# 1. parse all tables, establish family order and representative gene
family_order, family_seen = [], set()
representative, records = {}, []
for tf in sorted((RUN / "table").glob("*.tsv")):
    genome = tf.stem
    with open(tf, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            fam = row["family"]
            if fam not in family_seen:
                family_seen.add(fam)
                family_order.append(fam)
                representative[fam] = (genome, row["contig"],
                                       int(row["start"]), int(row["stop"]),
                                       row["strand"])
            records.append((row["gene"], genome, fam, row["partition"],
                            row["contig"], row["start"], row["stop"],
                            row["strand"]))

fam_to_node = {f: i for i, f in enumerate(family_order)}
print(f"family nodes: {len(family_order)}; gene records: {len(records)}")

# 2. group representative genes by genome and extract CDS
rep_by_genome = {}
for fam, (genome, contig, start, stop, strand) in representative.items():
    rep_by_genome.setdefault(genome, []).append(
        (fam, contig, start, stop, strand))

node_rep = {}
for genome, items in rep_by_genome.items():
    seqs = load_fasta(FASTA_DIR / f"{genome}.fasta")
    for fam, contig, start, stop, strand in items:
        ckey = contig.strip("|")
        if ckey not in seqs:
            ckey = contig
        src = seqs[ckey]
        lo, hi = min(start, stop), max(start, stop)
        cds = src[lo - 1:hi]
        if strand == "-":
            cds = revcomp(cds)
        node_rep[fam_to_node[fam]] = cds.upper()

assert len(node_rep) == len(family_order)

# 3. write node representative fasta
with open(OUT / "node_rep.fasta", "w") as fh:
    for node in range(len(family_order)):
        fh.write(f">node_{node}\n")
        s = node_rep[node]
        for i in range(0, len(s), 60):
            fh.write(s[i:i + 60] + "\n")

with open(OUT / "family_to_node.json", "w") as fh:
    json.dump(fam_to_node, fh, indent=2)

with gzip.open(OUT / "anchor_mapping.csv.gz", "wt", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["locus", "genome", "family", "node", "partition",
                "contig", "start", "stop", "strand"])
    for (locus, genome, fam, partition, contig, start, stop, strand) in records:
        w.writerow([locus, genome, fam, fam_to_node[fam], partition,
                    contig, start, stop, strand])

part_of = {}
for (locus, genome, fam, partition, *_) in records:
    part_of[fam] = partition
part_count = {}
for fam in family_order:
    p = part_of[fam]
    part_count[p] = part_count.get(p, 0) + 1

print("partition distribution:", part_count)
print("n_nodes:", len(family_order))
print("output:", OUT)
