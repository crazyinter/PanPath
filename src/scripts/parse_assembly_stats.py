#!/usr/bin/env python3
"""解析组装对比各 .time，输出 runtime、MaxRSS、组装路线总时间与加速比。"""
# --- portable work root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable work root ---

import re
from pathlib import Path

WORK = (_WORK / "assembly_compare")
GRADS = ["1", "0.5", "0.1", "0.05", "0.01", "0.001"]


def parse_time(path):
    if not path.exists():
        return None, None
    txt = path.read_text()
    m = re.search(r"Elapsed.*?: (\d+):(\d+\.\d+)", txt)
    rss = re.search(r"Maximum resident set size.*?: (\d+)", txt)
    el = int(m.group(1)) * 60 + float(m.group(2)) if m else None
    mb = int(rss.group(1)) / 1024 if rss else None
    return el, mb


rows = []
for g in GRADS:
    w = WORK / f"ecoli_{g}"
    pan, pan_m = parse_time(w / "panpath.time")
    mh, mh_m = parse_time(w / "megahit.time")
    pk, pk_m = parse_time(w / "prokka.time")
    rgi, rgi_m = parse_time(w / "rgi.rerun.time")
    total = mh + pk + rgi
    rows.append((g, pan, total, mh, pk, rgi, total / pan,
                 max(mh_m, pk_m, rgi_m)))

print(f"{'梯度':>6} {'PanPath':>8} {'组装总':>8} {'megahit':>8} {'prokka':>8} "
      f"{'rgi':>7} {'加速比':>7} {'峰值MB':>8}")
for r in rows:
    print(f"{r[0]:>6} {r[1]:>8.1f} {r[2]:>8.1f} {r[3]:>8.1f} {r[4]:>8.1f} "
          f"{r[5]:>7.1f} {r[6]:>7.1f} {r[7]:>8.0f}")
