#!/usr/bin/env python3
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[3])
# --- end portable project root ---

import sys
from pathlib import Path
from collections import Counter
sys.path.insert(0, str(_ROOT / "src/scripts"))
from extract_mutations import read_fasta, extract_gene, REF_LEN, SITES, MUT

refprot = {g: list(read_fasta(MUT / f"{g}_protein_sequence.fasta").values())[0]
           for g in REF_LEN}
files = sorted((_ROOT / "data/04_external/pilot_fasta").glob("*.fasta"))
diff = Counter(); frame_ok = Counter(); frame_bad = Counter()
for f in files[:120]:
    genes = extract_gene(read_fasta(f), f)
    for g in REF_LEN:
        prot = genes.get(g, "")
        d = len(prot) - REF_LEN[g]
        diff[(g, d)] += 1
        head = refprot[g][:12]
        if prot[:12] == head:
            frame_ok[g] += 1
        else:
            frame_bad[g] += 1
print("length diff (gene, extracted-ref):")
for k in sorted(diff, key=lambda x: (x[0], x[1])):
    print(" ", k, diff[k])
print("frame ok:", dict(frame_ok))
print("frame bad:", dict(frame_bad))
