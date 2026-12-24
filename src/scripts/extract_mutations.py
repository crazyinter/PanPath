#!/usr/bin/env python3
"""从 contig 提取 gyrA/parC/parE，翻译并检测临床耐药位点。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable project root ---

import csv
import subprocess
from pathlib import Path

G = _ROOT
MM = "/root/miniforge3/envs/panpath-graph/bin/minimap2"
MMI = str(_WORK / "panpath_anchor/mutation/three_genes.mmi")
MUT = (_WORK / "panpath_anchor/mutation")

# 标准密码子表
BASES = "TCAG"
AAS = ("FFLLSSSSYY**CC*W"
       "LLLLPPPPHHQQRRRR"
       "IIIMTTTTNNKKSSRR"
       "VVVVAAAADDEEGGGG")
CODON2AA = {b1 + b2 + b3: AAS[i*16 + j*4 + k]
            for i, b1 in enumerate(BASES) for j, b2 in enumerate(BASES)
            for k, b3 in enumerate(BASES)}
COMP = str.maketrans("ACGTacgt", "TGCAtgca")

# 参考蛋白长度与关注位点
REF_LEN = {"gyrA": 875, "parC": 752, "parE": 630}
SITES = {"gyrA": [83, 87], "parC": [80, 84], "parE": [476]}


def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]; seqs[name] = []
        else:
            seqs[name].append(line)
    return {k: "".join(v).upper() for k, v in seqs.items()}


def translate(dna):
    return "".join(CODON2AA.get(dna[i:i+3], "X") for i in range(0, len(dna) - 2, 3))


def extract_gene(contigs, gid):
    proc = subprocess.run([MM, "-t", "2", "-c", str(MMI), str(gid)],
                         capture_output=True, text=True)
    best = {}
    for line in proc.stdout.splitlines():
        p = line.split("\t")
        gene = p[5].split("_")[0]
        matches = int(p[9])
        if gene not in best or matches > best[gene][0]:
            best[gene] = (matches, p)
    out = {}
    for gene, (matches, p) in best.items():
        ct, qs, qe, strand = p[0], int(p[2]), int(p[3]), p[4]
        dna = contigs[ct][qs:qe]
        if strand == "-":
            dna = dna.translate(COMP)[::-1]
        prot = translate(dna).replace("*", "")
        out[gene] = prot
    return out


def main(fastadir, outcsv):
    refprot = {g: list(read_fasta(MUT / f"{g}_protein_sequence.fasta").values())[0]
               for g in REF_LEN}
    files = sorted(Path(fastadir).glob("*.fasta"))
    rows = []
    qc = {"frame_fail": 0, "truncated": 0}
    for f in files:
        gid = f.stem
        contigs = read_fasta(f)
        genes = extract_gene(contigs, f)
        row = {"genome_id": gid}
        for gene, sites in SITES.items():
            prot = genes.get(gene, "")
            frame_ok = prot[:12] == refprot[gene][:12]
            if not frame_ok:
                qc["frame_fail"] += 1
            for s in sites:
                if frame_ok and len(prot) >= s:
                    row[f"{gene}_{s}"] = prot[s-1]
                else:
                    if not frame_ok:
                        row[f"{gene}_{s}"] = "NA"
                    else:
                        qc["truncated"] += 1
                        row[f"{gene}_{s}"] = "NA"
        rows.append(row)

    fields = ["genome_id"] + [f"{g}_{s}" for g, ss in SITES.items() for s in ss]
    with open(outcsv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields); w.writeheader()
        w.writerows(rows)

    print(f"genomes={len(rows)} QC={qc}")
    from collections import Counter
    for col in fields[1:]:
        c = Counter(r[col] for r in rows)
        print(f"{col:10s}: {dict(c)}")


if __name__ == "__main__":
    import sys
    main(sys.argv[1], sys.argv[2])
