"""构建 308 大图 RGP 集合数据集：成员家族节点 + 功能多标签 + spot 分组。

主标签沿用 product 关键词 5 类（与 25 株可比，覆盖广）；
同时统计真实功能标签（CARD/VFDB）在 RGP 上的覆盖，供后续硬验证。
用法（WSL panpath-ml）：python src/scripts/build_set_dataset_308.py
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
    run = PROJECT_ROOT / "graphs/gene_graph_308/ppanggolin_run"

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
        PROJECT_ROOT / "data/03_processed/pangenome_pyg_308.pt",
        weights_only=False,
    )
    n2i = {nid: i for i, nid in enumerate(data.node_id)}
    prods = {nid: str(data.product[i]) for i, nid in enumerate(data.node_id)}
    real_labels = np.load(
        PROJECT_ROOT / "data/03_processed/features_308/functional_labels.npy"
    )

    label_names = list(SET_RULES.keys())
    samples = []
    real_covered = 0
    for rgp, fams in rgp_fam.items():
        member_idx = [n2i[f] for f in fams if f in n2i]
        if not member_idx:
            continue
        texts = [prods.get(f, "").lower() for f in fams]
        vec = [
            1 if any(any(k in t for k in kws) for t in texts) else 0
            for kws in SET_RULES.values()
        ]
        # 真实标签覆盖：成员中是否有任一被 CARD/VFDB 标注
        has_real = any((real_labels[m] != -1).any() for m in member_idx)
        real_covered += int(has_real)
        samples.append({
            "rgp": rgp,
            "members": member_idx,
            "label": vec if sum(vec) > 0 else [-1] * len(label_names),
            "spot": spot_of.get(rgp, f"_solo_{rgp}"),
            "has_real_label": has_real,
        })

    out_dir = PROJECT_ROOT / "data/03_processed/set_dataset_308"
    out_dir.mkdir(parents=True, exist_ok=True)
    torch.save(samples, out_dir / "rgp_sets.pt")
    with open(out_dir / "set_label_names.json", "w", encoding="utf-8") as fh:
        json.dump(label_names, fh, ensure_ascii=False, indent=2)

    weak_labeled = sum(1 for s in samples if s["label"][0] >= 0)
    print(f"集合样本: {len(samples)}；弱标签已标注 {weak_labeled}；"
          f"含真实标注成员 {real_covered}；"
          f"spot 分组 {len(set(s['spot'] for s in samples))}")
    y = np.array([s["label"] for s in samples if s["label"][0] >= 0])
    for j, name in enumerate(label_names):
        print(f"  {name:12s} {int((y[:, j] == 1).sum())}")


if __name__ == "__main__":
    main()
