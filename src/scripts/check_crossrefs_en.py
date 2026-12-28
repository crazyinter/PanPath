# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import re
from pathlib import Path

BASE = (_ROOT / "paper")
main = (BASE / "PanPath_正文_EN.md").read_text(encoding="utf-8")
supp = (BASE / "PanPath_Supplementary_EN.md").read_text(encoding="utf-8")

# ---- Defined numbering ----
main_tables = {int(n) for n in re.findall(r"\*\*Table (\d+)\.", main)}
main_figs = {int(n) for n in re.findall(r"!\[Figure (\d+)", main)}
supp_tables = {int(n) for n in re.findall(r"### Table S(\d+)", supp)}
supp_figs = {int(n) for n in re.findall(r"### Figure S(\d+)", supp)}

# Strip the "S" (supplementary) references first so they are not read as main refs
main_no_supp_t = re.sub(r"(?:Supplementary\s+)?Table S\d+", "", main)
main_no_supp_f = re.sub(r"(?:Supplementary\s+)?Fig(?:ure)?\.?\s*S\d+", "", main)

ref_main_t = {int(n) for n in re.findall(r"Table (\d+)", main_no_supp_t)}
ref_main_f = {int(n) for n in re.findall(r"Fig(?:ure)?\.?\s+(\d+)", main_no_supp_f)}
ref_supp_t = {int(n) for n in re.findall(r"Table S(\d+)", main)}
ref_supp_f = {int(n) for n in re.findall(r"Fig(?:ure)?\.?\s*S(\d+)", main)}

print("Main defined Table:", sorted(main_tables))
print("Main defined Figure:", sorted(main_figs))
print("SI defined Table S:", sorted(supp_tables))
print("SI defined Figure S:", sorted(supp_figs))
print()
print("Cited but undefined main Table:", sorted(ref_main_t - main_tables))
print("Cited but undefined main Figure:", sorted(ref_main_f - main_figs))
print("Cited but undefined SI Table S:", sorted(ref_supp_t - supp_tables))
print("Cited but undefined SI Figure S:", sorted(ref_supp_f - supp_figs))
print()

def continuous(s, name):
    if not s:
        print(f"{name}: empty")
        return
    miss = set(range(1, max(s) + 1)) - s
    print(f"{name} numbering 1..{max(s)} missing: {sorted(miss)}")

continuous(main_tables, "Main Table")
continuous(main_figs, "Main Figure")
continuous(supp_tables, "SI Table S")
continuous(supp_figs, "SI Figure S")
print()

# ---- References ----
# In-text citations [N] (bracketed), excluding the References list itself
ref_section = main.split("## References")[-1]
body_section = main.split("## References")[0]
def expand_citation(inner):
    nums = set()
    for part in inner.split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part:
            a, b = part.split("-")
            nums.update(range(int(a.strip()), int(b.strip()) + 1))
        else:
            nums.add(int(part))
    return nums

cited_refs = set()
for inner in re.findall(r"\[([0-9,\s\-]+)\]", body_section):
    cited_refs |= expand_citation(inner)
listed_refs = {int(n) for n in re.findall(r"^\[(\d+)\]", ref_section, flags=re.M)}
print("In-text citations [N]:", sorted(cited_refs))
print("Reference list entries:", sorted(listed_refs))
print("Cited but not listed:", sorted(cited_refs - listed_refs))
print("Listed but not cited:", sorted(listed_refs - cited_refs))
continuous(cited_refs, "In-text reference")
continuous(listed_refs, "Reference list")
