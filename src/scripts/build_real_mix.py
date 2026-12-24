#!/usr/bin/env python3
"""真实数据混合：真实群落背景 ERR10298189 + 目标株 562.100023 真实测序 reads。
背景固定 101 万 reads，掺入不同数量目标 reads，构造真实误差+真实背景的丰度梯度。"""
# --- portable work root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable work root ---

import gzip
import json
from pathlib import Path

import numpy as np

WORK = (_WORK / "real_mix")
WORK.mkdir(parents=True, exist_ok=True)
BG = (_WORK / "real_stool/ERR10298189_1.fastq.gz")
ECO = (_WORK / "panpath_anchor/real_reads/562.100023.fastq.gz")
rng = np.random.default_rng(20261218)


def read_records(path):
    recs = []
    with gzip.open(path, "rt") as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            seq = fh.readline()
            plus = fh.readline()
            qual = fh.readline()
            recs.append((h, seq, plus, qual))
    return recs


bg = read_records(BG)
eco = read_records(ECO)
n_bg = len(bg)
print(f"background reads={n_bg}, ecoli pool reads={len(eco)}", flush=True)

# 目标 reads 掺入量梯度
eco_counts = [1_000_000, 200_000, 50_000, 10_000, 3_000, 0]
truth = {}
for n_eco in eco_counts:
    if n_eco > 0:
        idx = rng.choice(len(eco), size=n_eco, replace=False)
        eco_sel = [eco[i] for i in idx]
    else:
        eco_sel = []
    total = n_bg + n_eco
    tag = f"mix_{n_eco}"
    with gzip.open(WORK / f"{tag}.fastq.gz", "wt") as out:
        for r in bg + eco_sel:
            out.write("".join(r))
    frac = n_eco / total
    truth[tag] = {"n_background": n_bg, "n_ecoli": n_eco,
                  "total": total, "true_ecoli_fraction": round(frac, 5)}
    print(f"{tag}: total={total} ecoli_frac={frac:.4f}", flush=True)

json.dump(truth, open(WORK / "real_mix_truth.json", "w"), indent=2)
print("done")
