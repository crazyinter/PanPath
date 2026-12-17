"""从 product 自由文本构建第一版多标签功能数据集（12 类）。

命中至少一类的节点给出完整 0/1 标签向量；未命中任何类别的节点标记为
未标注（-1），由 focal loss 忽略。产出标签矩阵与标签名清单。

用法（WSL panpath-ml）：python src/scripts/build_labels.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

import numpy as np
import torch

CATEGORY_RULES: dict[str, list[str]] = {
    "transporter": ["transport", "permease", "efflux", "symporter", "antiporter", "porter"],
    "transferase": ["transferase", "transaminase", "synthase", "synthetase"],
    "mobile_element": ["transposase", "integrase", "recombinase", "phage", "prophage"],
    "transcription_regulator": ["transcriptional regulator", "repressor", "activator", "transcription factor"],
    "hydrolase": ["hydrolase", "amidase", "esterase", "phosphatase", "peptidase", "protease"],
    "oxidoreductase": ["reductase", "dehydrogenase", "oxidase"],
    "kinase": ["kinase", "phosphorylase"],
    "membrane": ["membrane protein", "inner membrane", "outer membrane", "integral membrane"],
    "chaperone": ["chaperone", "heat shock"],
    "resistance": ["resistance", "beta-lactam", "antibiotic", "multidrug"],
    "ribosomal": ["ribosomal", "ribosome"],
    "sensory": ["sensor", "histidine kinase", "two-component", "chemotaxis"],
}


def main() -> None:
    data = torch.load(
        PROJECT_ROOT / "data/03_processed/pangenome_pyg.pt",
        weights_only=False,
    )
    labels = list(CATEGORY_RULES.keys())
    n, c = data.num_nodes, len(labels)
    y = np.full((n, c), -1, dtype=np.int8)

    for i, raw in enumerate(data.product):
        text = str(raw).lower()
        vec = [1 if any(k in text for k in kws) else 0 for kws in CATEGORY_RULES.values()]
        if sum(vec) > 0:
            y[i] = vec

    out_dir = PROJECT_ROOT / "data/03_processed/features"
    np.save(out_dir / "labels_product_multilabel.npy", y)
    with open(out_dir / "label_names.json", "w", encoding="utf-8") as fh:
        json.dump(labels, fh, ensure_ascii=False, indent=2)

    annotated = int((y >= 0).all(axis=1).sum())
    print(f"标签矩阵: {y.shape}；已标注节点 {annotated}/{n}")
    for j, name in enumerate(labels):
        print(f"  {name:24s} {int((y[:, j] == 1).sum())}")


if __name__ == "__main__":
    main()
