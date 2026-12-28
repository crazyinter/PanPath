"""基于留出基因组的完整序列生成模拟 Illumina paired reads。

从 data/01_raw/genomes/<genome>/ 下的 *_genomic.fna 出发，用 wgsim 生成
150bp paired reads（默认错误率 1%、插入片段均值 350），覆盖全部基因与基因间区。
用法（WSL panpath-ml）：python src/scripts/prepare_holdout_reads.py [GENOME] [NPAIRS]
"""
from __future__ import annotations

import gzip
import subprocess
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
genome = sys.argv[1] if len(sys.argv) > 1 else "GCF_051521945.1"
npairs = sys.argv[2] if len(sys.argv) > 2 else "500000"

gdir = PROJECT_ROOT / "data/01_raw/genomes" / genome
fnas = list(gdir.glob("*_genomic.fna"))
if not fnas:
    raise SystemExit(f"未找到完整基因组 fna：{gdir}")
ref = fnas[0]

outdir = PROJECT_ROOT / "data/03_processed" / f"holdout_{genome}"
outdir.mkdir(parents=True, exist_ok=True)
r1, r2 = outdir / "R1.fastq", outdir / "R2.fastq"

cmd = ["wgsim", "-e", "0.01", "-d", "350", "-s", "50",
       "-1", "150", "-2", "150", "-N", str(npairs),
       "-r", "0", "-R", "0",
       str(ref), str(r1), str(r2), str(outdir / "wgsim.log")]
subprocess.run(cmd, check=True)
subprocess.run(["gzip", "-f", str(r1), str(r2)], check=True)

nlines = sum(1 for _ in gzip.open(outdir / "R1.fastq.gz", "rt"))
print(f"参考 {ref.name}")
print(f"生成 R1 reads {nlines // 4} 条")
print("目录：", outdir)
