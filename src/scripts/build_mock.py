#!/usr/bin/env python3
"""构建多物种混合 mock 群落：大肠杆菌丰度梯度，背景9物种等比例。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable project root ---

import json
import subprocess
from pathlib import Path

G = _ROOT
MS = G / "data/04_external/mock_species"
WORK = (_WORK / "mock_work"); WORK.mkdir(parents=True, exist_ok=True)
WGSIM = "/usr/bin/wgsim"
TOTAL = 5_000_000
ECOLI = "562.100023"
ECOLI_FA = G / f"data/04_external/full_fasta/{ECOLI}.fasta"
GRADIENTS = [1.0, 0.5, 0.1, 0.05, 0.01, 0.001, 0.0]

background = sorted(p.stem for p in MS.glob("*.fasta"))
fastas = {s: MS / f"{s}.fasta" for s in background}
fastas["Ecoli"] = ECOLI_FA


def gen(fasta, n, out):
    subprocess.run([WGSIM, "-e", "0.01", "-d", "350", "-1", "150", "-2", "150",
                    "-N", str(n), str(fasta), str(out), "/dev/null"], check=True)


truth = {}
for f in GRADIENTS:
    tag = f"ecoli_{f:g}"
    counts = {"Ecoli": round(TOTAL * f)}
    bg_total = TOTAL - counts["Ecoli"]
    per = bg_total // len(background)
    for s in background:
        counts[s] = per
    # 修正舍入误差到第一个背景物种
    counts[background[0]] += TOTAL - sum(counts.values())
    parts = []
    for s, n in counts.items():
        if n <= 0:
            continue
        part = WORK / f"{tag}_{s}.fastq"
        gen(fastas[s], n, part)
        parts.append(part)
    merged = WORK / f"{tag}.fastq"
    with open(merged, "wb") as fh:
        for p in parts:
            fh.write(p.read_bytes()); p.unlink()
    truth[tag] = {"ecoli_fraction": f, "counts": counts,
                  "total_reads": sum(counts.values())}
    print(f"{tag}: ecoli={counts['Ecoli']} total={sum(counts.values())}", flush=True)

json.dump(truth, open(G / "data/04_external/mock_truth.json", "w"), indent=2)
print("\nsaved ground truth")
