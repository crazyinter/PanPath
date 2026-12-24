"""PanPath 命令行入口：reads 锚定与样本表型推理。

子命令：
  anchor  把 reads fasta 锚定到泛基因组核酸库，输出节点证据 TSV
  infer   读取节点证据，结合节点功能标签输出样本表型

示例：
  python -m panpath.cli anchor --reads sample.fasta --out evidence.tsv \
      --leave-self GCF_xxx
  python -m panpath.cli infer --evidence evidence.tsv --out phenotype.json
"""
from __future__ import annotations
# --- portable work root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable work root ---

import argparse
import json
import pickle
from pathlib import Path

import numpy as np

from panpath.wp3_clinical.pipeline import anchor_reads, aggregate_phenotype

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_DB = (_WORK / "panpath_anchor/mmseqs_db/cds_db")
DEFAULT_MMSEQS = "/root/miniforge3/envs/panpath-graph/bin/mmseqs"
ANCHOR = ROOT / "data/03_processed/anchor_308"
CLEAN = ROOT / "data/03_processed/clean_labels_308"
CACHE = (_WORK / "panpath_anchor/pathB_cache")

def cmd_anchor(args) -> None:
    locus_to_node = json.load(open(ANCHOR / "locus_to_node.json"))
    locus_genome = None
    if args.leave_self:
        locus_genome = pickle.load(open(CACHE / "locus_genome.pkl", "rb"))
    node_reads = anchor_reads(
        args.reads, args.db, args.work, args.mmseqs_bin, locus_to_node,
        threads=args.threads, locus_genome=locus_genome,
        leave_genome=args.leave_self, min_reads=args.min_reads)
    with open(args.out, "w") as fh:
        for n, r in sorted(node_reads.items()):
            fh.write(f"{n}\t{r}\n")
    print(f"锚定节点 {len(node_reads)}，证据写入 {args.out}")

def cmd_infer(args) -> None:
    node_reads = {}
    for line in open(args.evidence):
        n, r = line.rstrip("\n").split("\t")
        node_reads[int(n)] = int(r)
    amr_lab = np.load(CLEAN / "acquired_amr_node_labels.npy")
    vf_lab = np.load(CLEAN / "acquired_vf_node_labels.npy")
    node_labels = np.hstack([amr_lab, vf_lab])
    names = (json.load(open(CLEAN / "acquired_amr_families.json"))
             + json.load(open(CLEAN / "acquired_vf_names.json")))
    phenotype = aggregate_phenotype(node_reads, node_labels, names)
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(phenotype, fh, ensure_ascii=False, indent=2)
    pos = [k for k, v in phenotype.items() if v]
    print(f"阳性表型 {len(pos)} 个，写入 {args.out}")
    for k in pos:
        print(f"  {k}")

def main() -> None:
    parser = argparse.ArgumentParser(prog="panpath")
    sub = parser.add_subparsers(dest="command", required=True)

    p_a = sub.add_parser("anchor", help="reads 锚定到泛基因组")
    p_a.add_argument("--reads", required=True)
    p_a.add_argument("--out", required=True)
    p_a.add_argument("--db", default=str(DEFAULT_DB))
    p_a.add_argument("--work", default="/tmp/panpath_anchor_cli")
    p_a.add_argument("--mmseqs-bin", default=DEFAULT_MMSEQS)
    p_a.add_argument("--threads", type=int, default=16)
    p_a.add_argument("--min-reads", type=int, default=1)
    p_a.add_argument("--leave-self", default=None,
                     help="传入基因组 accession，模拟跨株锚定")
    p_a.set_defaults(func=cmd_anchor)

    p_i = sub.add_parser("infer", help="节点证据推理样本表型")
    p_i.add_argument("--evidence", required=True)
    p_i.add_argument("--out", required=True)
    p_i.set_defaults(func=cmd_infer)

    args = parser.parse_args()
    args.func(args)

if __name__ == "__main__":
    main()
