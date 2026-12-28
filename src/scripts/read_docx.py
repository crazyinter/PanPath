# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import re
import zipfile

p = str(_ROOT / "data/06_external/rase/supp.docx")
with zipfile.ZipFile(p) as z:
    xml = z.read("word/document.xml").decode("utf-8", "ignore")

# extract text runs, keep paragraph breaks
paras = re.split(r"</w:p>", xml)
out = []
for para in paras:
    texts = re.findall(r"<w:t[^>]*>(.*?)</w:t>", para, flags=re.S)
    line = "".join(texts)
    line = re.sub(r"<[^>]+>", "", line)
    if line.strip():
        out.append(line.strip())

full = "\n".join(out)
print(f"paragraphs={len(out)} chars={len(full)}")
print("=" * 70)
# print lines mentioning data / accession / availability / ENA / SRA / PRJ
for i, line in enumerate(out):
    if re.search(r"(?i)data|access|avail|ena|sra|prj|deposit|repository|sequenc|read", line):
        print(f"[{i}] {line}")
