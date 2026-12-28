#!/usr/bin/env python3
# --- portable work root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[3])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable work root ---

import subprocess
from pathlib import Path

ROOT = (_WORK / "panpath_anchor")
REAL = ROOT / "real_reads"
MM = "/root/miniforge3/envs/panpath-graph/bin/minimap2"
SEQKIT = "/root/miniforge3/envs/panpath-graph/bin/seqkit"
MMI = ROOT / "node_rep.mmi"

for gz in sorted(REAL.glob("*.fastq.gz")):
    gid = gz.name.replace(".fastq.gz", "")
    stats = subprocess.run([SEQKIT, "stats", str(gz)], capture_output=True, text=True).stdout
    nreads = stats.strip().split("\n")[1].split()[3].replace(",", "")

    sub = REAL / f"{gid}.300k.fastq"
    proc = subprocess.run([MM, "-t", "4", "-N", "30", "--secondary=yes",
                           str(MMI), str(sub)],
                          capture_output=True, text=True)
    lines = proc.stdout.splitlines()
    mapped_reads = len(set(p.split("\t")[0] for p in lines))
    sub_n = int(subprocess.run([SEQKIT, "stats", str(sub)], capture_output=True,
                               text=True).stdout.strip().split("\n")[1].split()[3].replace(",", ""))
    print(f"{gid}: raw reads={nreads} sampled={sub_n} mapped={mapped_reads} "
          f"map rate={mapped_reads/max(sub_n,1):.3f}")
