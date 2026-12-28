"""集合级基线：成员 ESM 平均 + 线性分类（无图、无注意力），与完整 PanPath 对比。

用同一 spot 划分，隔离"纯集合组成"信息，量化节点 GNN 与 Set Transformer 的增益。
用法（WSL panpath-ml）：python src/scripts/baselines_set.py
"""
from __future__ import annotations

import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

import numpy as np
import torch
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, f1_score
from sklearn.multiclass import OneVsRestClassifier
from sklearn.preprocessing import StandardScaler


def group_split(samples, ratios=(0.7, 0.15, 0.15), seed=42):
    """按 spot 分组整体划分。"""
    groups = {}
    for s in samples:
        groups.setdefault(s["spot"], []).append(s)
    keys = sorted(groups)
    rng = np.random.default_rng(seed)
    rng.shuffle(keys)
    total = sum(len(groups[k]) for k in keys)
    n_tr, n_va = ratios[0] * total, (ratios[0] + ratios[1]) * total
    out, cur = {"train": [], "val": [], "test": []}, 0
    for k in keys:
        target = "train" if cur < n_tr else ("val" if cur < n_va else "test")
        out[target].extend(groups[k])
        cur += len(groups[k])
    return out


def main() -> None:
    device = "cpu"
    fd = PROJECT_ROOT / "data/03_processed/features"
    esm = np.load(fd / "esm_features.npy")
    samples = torch.load(
        PROJECT_ROOT / "data/03_processed/set_dataset/rgp_sets.pt"
    )
    split = group_split(samples)
    split = {k: [s for s in v if s["label"][0] >= 0] for k, v in split.items()}

    def set_vectors(subset):
        vecs, labels = [], []
        for s in subset:
            members = np.array(s["members"])
            vecs.append(esm[members].mean(axis=0))
            labels.append(s["label"])
        return np.array(vecs), np.array(labels)

    Xtr, ytr = set_vectors(split["train"])
    Xte, yte = set_vectors(split["test"])
    sc = StandardScaler().fit(Xtr)
    clf = OneVsRestClassifier(LogisticRegression(max_iter=1000, C=1.0))
    clf.fit(sc.transform(Xtr), ytr)
    score = clf.predict_proba(sc.transform(Xte))
    ypred = (score >= 0.5).astype(int)
    print("=== ESM-mean 集合基线（无图）===")
    print(
        f"micro-F1 {f1_score(yte, ypred, average='micro'):.4f}  "
        f"macro-F1 {f1_score(yte, ypred, average='macro'):.4f}  "
        f"mAP {average_precision_score(yte, score, average='macro'):.4f}"
    )
    print("对比完整 PanPath：micro-F1 0.8211 / macro-F1 0.7450 / mAP 0.7905")


if __name__ == "__main__":
    main()
