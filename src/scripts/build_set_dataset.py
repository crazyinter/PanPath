"""构建 RGP 集合级数据集：成员家族节点 + 功能多标签 + spot 分组。

集合标签由成员 product 聚合得到，无明确功能的 RGP 标记为未标注（-1）。
spot 分组用于划分时把同一插入热点的 RGP 整体分配，防止跨集合泄漏。

用法（WSL panpath-ml）：python src/scripts/build_set_dataset.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

import collections

import numpy as np
import torch

SET_RULES = {
    "mobile": ["transposase", "integrase", "recombinase", "insertion sequence"],
    "metabolism": ["metabolism", "metabolic", "biosynthesis", "dehydrogenase", "synthase"],
    "secretion": ["secretion", "type iii", "type iv", "pilus"],
    "phage": ["phage", "prophage", "tail", "portal", "capsid", "terminase"],
    "resistance": ["resistance", "beta-lactam", "efflux", "antibiotic", "multidrug"],
}


def main() -> None:
    root = PROJECT_ROOT
    run = root / "graphs/gene_graph/ppanggolin_run"

    rgp_fam = collections.defaultdict(list)
    with open(run / "rgp_families.tsv") as fh:
        next(fh)
        for line in fh:
            r, f = line.rstrip().split("\t")
            rgp_fam[r].append(f)

    spot_of = {}
    with open(run / "spots.tsv") as fh:
        next(fh)
        for line in fh:
            spot, r = line.rstrip().split("\t")
            spot_of[r] = spot

    data = torch.load(
        root / "data/03_processed/pangenome_pyg.pt", weights_only=False
    )
    n2i = {nid: i for i, nid in enumerate(data.node_id)}
    prods = {nid: str(data.product[i]) for i, nid in enumerate(data.node_id)}

    label_names = list(SET_RULES.keys())
    samples = []
    for rgp, fams in rgp_fam.items():
        member_idx = [n2i[f] for f in fams if f in n2i]
        if not member_idx:
            continue
        texts = [prods.get(f, "").lower() for f in fams]
        vec = [
            1 if any(any(k in t for k in kws) for t in texts) else 0
            for kws in SET_RULES.values()
        ]
        samples.append({
            "rgp": rgp,
            "members": member_idx,
            "label": vec if sum(vec) > 0 else [-1] * len(label_names),
            "spot": spot_of.get(rgp, f"_solo_{rgp}"),
        })

    out_dir = root / "data/03_processed/set_dataset"
    out_dir.mkdir(parents=True, exist_ok=True)
    torch.save(samples, out_dir / "rgp_sets.pt")
    with open(out_dir / "set_label_names.json", "w", encoding="utf-8") as fh:
        json.dump(label_names, fh, ensure_ascii=False, indent=2)

    labeled = sum(1 for s in samples if s["label"][0] >= 0)
    print(f"集合样本: {len(samples)}；已标注 {labeled}；spot 分组 {len(set(s['spot'] for s in samples))}")
    y = np.array([s["label"] for s in samples if s["label"][0] >= 0])
    for j, name in enumerate(label_names):
        print(f"  {name:12s} {int((y[:, j] == 1).sum())}")


if __name__ == "__main__":
    main()
