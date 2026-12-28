# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import re
from pathlib import Path

BASE = (_ROOT / "paper")
main = (BASE / "PanPath_正文.md").read_text(encoding="utf-8")
supp = (BASE / "PanPath_附件.md").read_text(encoding="utf-8")

# 定义的编号
main_tables = set(int(n) for n in re.findall(r"\*\*Table (\d+)\.", main))
main_figs = set(int(n) for n in re.findall(r"!\[Figure (\d+)", main))
supp_tables = set(int(n) for n in re.findall(r"### Table S(\d+)", supp))
supp_figs = set(int(n) for n in re.findall(r"### Figure S(\d+)", supp))

# 正文里的引用
ref_main_t = set(int(n) for n in re.findall(r"Table (\d+)", main))
ref_main_f = set(int(n) for n in re.findall(r"Figure (\d+)", main))
ref_supp_t = set(int(n) for n in re.findall(r"Table S(\d+)", main))
ref_supp_f = set(int(n) for n in re.findall(r"Figure S(\d+)", main))

print("正文定义 Table:", sorted(main_tables))
print("正文定义 Figure:", sorted(main_figs))
print("附件定义 Table S:", sorted(supp_tables))
print("附件定义 Figure S:", sorted(supp_figs))
print()
print("正文引用但未定义的 Table:", sorted(ref_main_t - main_tables))
print("正文引用但未定义的 Figure:", sorted(ref_main_f - main_figs))
print("正文引用但附件未定义的 Table S:", sorted(ref_supp_t - supp_tables))
print("正文引用但附件未定义的 Figure S:", sorted(ref_supp_f - supp_figs))
print()
# 连续性检查
def continuous(s, name):
    exp = set(range(1, max(s) + 1))
    miss = exp - s
    print(f"{name} 编号 1..{max(s)} 缺失: {sorted(miss)}")
continuous(main_tables, "正文 Table")
continuous(main_figs, "正文 Figure")
continuous(supp_tables, "附件 Table S")
continuous(supp_figs, "附件 Figure S")
