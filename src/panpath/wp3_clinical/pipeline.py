"""WP3 核心管线：reads 锚定 → 节点证据 → 样本表型（参数化，不硬编码路径）。

对外提供：
  anchor_reads        调用 MMseqs2 把 reads 锚定到节点，返回节点 reads 证据
  aggregate_phenotype 节点证据 + 节点功能标签 → 样本级多标签表型
"""
from __future__ import annotations

import json
import shutil
import subprocess
from pathlib import Path

import numpy as np


def _run(cmd: list[str]) -> None:
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(
            f"命令失败: {' '.join(cmd)}\n{proc.stderr[:800]}")


def anchor_reads(
    reads_fasta: str | Path,
    target_db: str | Path,
    work_dir: str | Path,
    mmseqs_bin: str,
    locus_to_node: dict[str, int],
    threads: int = 16,
    locus_genome: dict[str, str] | None = None,
    leave_genome: str | None = None,
    min_reads: int = 1,
) -> dict[int, int]:
    """MMseqs2 核酸搜索并把每条 read 解析到 bits 最高的可映射节点。

    leave_genome 传入时，模拟跨株锚定，过滤命中到该基因组自身的 locus。
    返回 {node: 支持 reads 数}。
    """
    work_dir = Path(work_dir)
    if work_dir.exists():
        shutil.rmtree(work_dir)
    work_dir.mkdir(parents=True)
    qdb, res, m8 = work_dir / "q", work_dir / "r", work_dir / "h.m8"

    _run([mmseqs_bin, "createdb", str(reads_fasta), str(qdb)])
    _run([mmseqs_bin, "search", str(qdb), str(target_db), str(res),
          str(work_dir / "tmp"), "--search-type", "3",
          "--threads", str(threads)])
    _run([mmseqs_bin, "convertalis", str(qdb), str(target_db), str(res),
          str(m8), "--format-output", "query,target,bits",
          "--threads", str(threads)])

    # m8 按 query 分组、组内按 bits 降序；每 read 取首个通过过滤的节点
    node_reads: dict[int, int] = {}
    done: set[str] = set()
    for line in open(m8):
        q, t = line.rstrip("\n").split("\t")[:2]
        if q in done:
            continue
        if leave_genome is not None and locus_genome is not None \
                and locus_genome.get(t) == leave_genome:
            continue
        if t in locus_to_node:
            node = locus_to_node[t]
            node_reads[node] = node_reads.get(node, 0) + 1
            done.add(q)
    if min_reads > 1:
        node_reads = {n: r for n, r in node_reads.items() if r >= min_reads}
    return node_reads


def aggregate_phenotype(
    node_reads: dict[int, int],
    node_labels: np.ndarray,
    label_names: list[str],
) -> dict[str, int]:
    """锚定节点的功能标签逐列 OR，返回 {标签名: 0/1}。"""
    profile = np.zeros(node_labels.shape[1], dtype=int)
    for n in node_reads:
        profile |= (node_labels[n] == 1).astype(int)
    return {name: int(profile[j]) for j, name in enumerate(label_names)}


def save_evidence(node_reads: dict[int, int], out_path: str | Path) -> None:
    Path(out_path).write_text(
        "\n".join(f"{node}\t{reads}" for node, reads in
                  sorted(node_reads.items())))
