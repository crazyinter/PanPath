"""WP12 建图链路汇总：从各工具输出与 run.log 提取家族数、分区、时间、内存。

所有数值从源文件动态读取，生成 graph_baseline_summary.json 供论文引用。
"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import json
import re
from pathlib import Path

BASE = _ROOT
WP = BASE / "data/05_results/wp12_baseline"


def time_mem(run_log):
    text = Path(run_log).read_text(errors="ignore")
    elapsed = re.search(r"Elapsed \(wall clock\).*?: (\d+):(\d+\.\d+)", text)
    if elapsed:
        secs = int(elapsed.group(1)) * 60 + float(elapsed.group(2))
    else:
        secs = None
    rss = re.search(r"Maximum resident set size \(kbytes\): (\d+)", text)
    return {
        "elapsed_sec": round(secs, 1) if secs else None,
        "peak_rss_mb": round(int(rss.group(1)) / 1024, 1) if rss else None,
    }


summary = {}

# 线性参考 MG1655：单基因组
mg_gff = BASE / "data/01_raw/reference_MG1655/GCF_000005845.2_ASM584v2_genomic.gff.gz"
import gzip
with gzip.open(mg_gff, "rt") as fh:
    cds = sum(1 for line in fh if "\tCDS\t" in line)
summary["linear_MG1655"] = {
    "total_families": cds, "partitions": {}, "note": "单一线性参考，无泛基因组分区",
}

# Roary
roary = {}
for line in (WP / "roary_out/summary_statistics.txt").read_text().splitlines():
    parts = line.split("\t")
    if parts[0].startswith("Core"):
        roary["core"] = int(parts[-1])
    elif parts[0].startswith("Soft"):
        roary["soft_core"] = int(parts[-1])
    elif parts[0].startswith("Shell"):
        roary["shell"] = int(parts[-1])
    elif parts[0].startswith("Cloud"):
        roary["cloud"] = int(parts[-1])
    elif parts[0].startswith("Total"):
        roary["total"] = int(parts[-1])
summary["roary"] = {
    "total_families": roary["total"],
    "partitions": {"core": roary["core"], "soft_core": roary["soft_core"],
                   "shell": roary["shell"], "cloud": roary["cloud"]},
    **time_mem(WP / "roary_out/run.log"),
}

# Panaroo
pan = {}
for line in (WP / "panaroo_out/summary_statistics.txt").read_text().splitlines():
    parts = line.split("\t")
    if parts[0].startswith("Core"):
        pan["core"] = int(parts[-1])
    elif parts[0].startswith("Soft"):
        pan["soft_core"] = int(parts[-1])
    elif parts[0].startswith("Shell"):
        pan["shell"] = int(parts[-1])
    elif parts[0].startswith("Cloud"):
        pan["cloud"] = int(parts[-1])
    elif parts[0].startswith("Total"):
        pan["total"] = int(parts[-1])
summary["panaroo"] = {
    "total_families": pan["total"],
    "partitions": {"core": pan["core"], "soft_core": pan["soft_core"],
                   "shell": pan["shell"], "cloud": pan["cloud"]},
    **time_mem(WP / "panaroo_out/run.log"),
}

# PPanGGOLiN（persistent/shell/cloud 三分）：统计写在 run.log
pp_log = (WP / "ppanggolin_out/run.log").read_text(errors="ignore")
def grab(pattern):
    m = re.search(pattern, pp_log)
    return int(m.group(1)) if m else None
pp = {
    "total": grab(r"Families: (\d+)"),
    "persistent": grab(r"Persistent:\s*\n\s*Family_count: (\d+)"),
    "shell": grab(r"Shell:\s*\n\s*Family_count: (\d+)"),
    "cloud": grab(r"Cloud:\s*\n\s*Family_count: (\d+)"),
    "edges": grab(r"Edges: (\d+)"),
}
summary["ppanggolin"] = {
    "total_families": pp["total"],
    "partitions": {"persistent": pp["persistent"], "shell": pp["shell"],
                   "cloud": pp["cloud"]},
    "edges": pp["edges"],
    **time_mem(WP / "ppanggolin_out/run.log"),
}

out = WP / "graph_baseline_summary.json"
out.write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
print("\nwrote", out)
