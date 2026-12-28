"""分层分析：按分区与蛋白长度，比较 PanPath 与 ESM-only 在难节点上的表现。

聚焦 ESM 单独可能失效的 cloud 孤儿与短序列节点，验证图是否在这些节点补位。
用法（WSL panpath-ml）：python src/scripts/stratified_analysis.py
"""
from __future__ import annotations

import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

import numpy as np
import torch
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score
from sklearn.multiclass import OneVsRestClassifier
from sklearn.preprocessing import StandardScaler

from panpath.wp2_annotation import build_relation_edge_index
from panpath.wp2_annotation.model import PanPathEncoder
from panpath.wp2_annotation.multilabel import FocalLoss, MultiLabelHead
from panpath.wp2_annotation.splits import mmseqs_split

EPOCHS = 200


def map_on_subset(y_true, score, idx):
    if len(idx) == 0:
        return float("nan")
    return average_precision_score(y_true[idx], score[idx], average="macro")


def main() -> None:
    device = "cuda"
    fd = PROJECT_ROOT / "data/03_processed/features"
    esm_np = np.load(fd / "esm_features.npy")
    kmer_np = np.load(fd / "kmer_features.npy")
    struct_np = np.load(fd / "structural_features.npy")
    labels = torch.tensor(
        np.load(fd / "labels_product_multilabel.npy"), dtype=torch.long
    )
    data = torch.load(
        PROJECT_ROOT / "data/03_processed/pangenome_pyg.pt", weights_only=False
    )
    tsv = PROJECT_ROOT / "data/03_processed/mmseqs/cluster_cluster.tsv"
    split = mmseqs_split(tsv, labels)
    y_np = labels.numpy()
    tr, te = split["train"], split["test"]

    ei, rt, nr, ew = build_relation_edge_index(
        data.edge_index, data.pav, top_k=10
    )
    esm = torch.tensor(esm_np, dtype=torch.float32).to(device)
    kmer = torch.tensor(kmer_np, dtype=torch.float32).to(device)
    struct = torch.tensor(struct_np, dtype=torch.float32).to(device)
    labels_d = labels.to(device)
    ei, rt, ew = ei.to(device), rt.to(device), ew.to(device)

    encoder = PanPathEncoder(
        esm_dim=esm.size(1), kmer_dim=kmer.size(1), struct_dim=struct.size(1),
        hidden_dim=256, num_relations=nr, gnn_layers=3, heads=4,
        dropout=0.2, use_hypergraph=True,
    ).to(device)
    head = MultiLabelHead(256, labels.size(1)).to(device)
    focal = FocalLoss(gamma=2.0)
    opt = torch.optim.AdamW(
        list(encoder.parameters()) + list(head.parameters()), lr=1e-3
    )
    train_labels = torch.full_like(labels_d, -1)
    tr_t = torch.tensor(tr, device=device)
    train_labels[tr_t] = labels_d[tr_t]
    for _ in range(EPOCHS):
        encoder.train(); head.train(); opt.zero_grad()
        h = encoder(esm, kmer, struct, ei, rt, ew, data.walks)
        loss = focal(head(h), train_labels)
        loss.backward(); opt.step()
    encoder.eval(); head.eval()
    with torch.no_grad():
        h = encoder(esm, kmer, struct, ei, rt, ew, data.walks)
        pp_score = torch.sigmoid(head(h)).cpu().numpy()

    sc = StandardScaler().fit(esm_np[tr])
    clf = OneVsRestClassifier(LogisticRegression(max_iter=1000, C=1.0))
    clf.fit(sc.transform(esm_np[tr]), y_np[tr])
    es_score = clf.predict_proba(sc.transform(esm_np))

    part = data.partition_id.numpy()
    length = data.gene_length.numpy()
    part_name = {0: "persistent", 1: "shell", 2: "cloud"}

    print("=== 按分区（test 内）mAP ===")
    for p in (0, 1, 2):
        sub = np.array([i for i in te if part[i] == p])
        print(
            f"{part_name[p]:10s} n={len(sub):4d}  PanPath {map_on_subset(y_np, pp_score, sub):.3f}  "
            f"ESM {map_on_subset(y_np, es_score, sub):.3f}"
        )

    print("=== 按蛋白长度（test 内）mAP ===")
    bins = [(0, 300), (300, 600), (600, 1000), (1000, 10**9)]
    for lo, hi in bins:
        sub = np.array([i for i in te if lo <= length[i] < hi])
        print(
            f"{lo:5d}-{hi if hi<10**8 else 'inf':>5} n={len(sub):4d}  "
            f"PanPath {map_on_subset(y_np, pp_score, sub):.3f}  "
            f"ESM {map_on_subset(y_np, es_score, sub):.3f}"
        )


if __name__ == "__main__":
    main()
