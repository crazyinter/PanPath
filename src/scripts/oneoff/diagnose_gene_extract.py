#!/usr/bin/env python3
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[3])
# --- end portable project root ---

import subprocess
from pathlib import Path
import sys
sys.path.insert(0, str(_ROOT / "src/scripts"))
from extract_mutations import read_fasta, translate, MM, MMI, MUT

f = sorted((_ROOT / "data/04_external/pilot_fasta").glob("*.fasta"))[0]
print("file:", f.name)
proc = subprocess.run([MM, "-t", "2", "-c", str(MMI), str(f)], capture_output=True, text=True)
for line in proc.stdout.splitlines():
    p = line.split("\t")
    if "gyrA" in p[5]:
        print("gene(target)=", p[5], "tlen=", p[6], "tstart=", p[7], "tend=", p[8],
              "q(contig)start=", p[2], "qend=", p[3], "strand=", p[4],
              "qlen=", p[1], "matches=", p[9])
        ct, qs, qe, strand = p[0], int(p[2]), int(p[3]), p[4]
        contigs = read_fasta(f)
        dna = contigs[ct][qs:qe]
        if strand == "-":
            comp = str.maketrans("ACGTacgt", "TGCAtgca"); dna = dna.translate(comp)[::-1]
        prot = translate(dna)
        print("extracted len:", len(dna), "prot len:", len(prot), "mod3:", len(dna) % 3)
        print("extracted prot head:", prot[:25])
        ref = read_fasta(MUT / "gyrA_protein_sequence.fasta")
        refprot = list(ref.values())[0]
        print("reference prot head:", refprot[:25])
        print("reference prot len:", len(refprot))
