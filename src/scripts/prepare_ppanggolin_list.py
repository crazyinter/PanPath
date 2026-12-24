# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import os

ROOT = str(_ROOT)
GEN = f"{ROOT}/data/01_raw/genomes"
BASE = f"{ROOT}/data/05_results/wp12_baseline"

with open(f"{BASE}/selected_50.txt") as fh:
    subset = [l.strip() for l in fh if l.strip()]

lines = []
for gcf in subset:
    gdir = os.path.join(GEN, gcf)
    files = os.listdir(gdir)
    fna = next((f for f in files if f.endswith(".fna")), None)
    if fna is None:
        fna = next(f for f in files if f.endswith(".fna.gz"))
    lines.append(f"{gcf}\t{os.path.join(gdir, fna)}")

with open(f"{BASE}/ppanggolin_fasta_list.tsv", "w") as fh:
    fh.write("\n".join(lines) + "\n")
print("wrote", len(lines), "entries")
