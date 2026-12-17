"""WP2 评估：分层划分 → 训练（仅 train 标签进 loss）→ test 多标签指标。

转导式设置：图结构与全部节点特征可见，监督只作用于 train 节点。
报告每类 precision/recall/F1/AP 与 macro/micro F1、mAP。

用法（WSL panpath-ml）：
  python src/scripts/evaluate_wp2.py --ft_epochs 80 --ssl_epochs 20
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

import numpy as np
import torch
from sklearn.metrics import (
    average_precision_score,
    classification_report,
    f1_score,
)

from panpath.wp2_annotation import build_relation_edge_index
from panpath.wp2_annotation.model import PanPathEncoder
from panpath.wp2_annotation.multilabel import FocalLoss, MultiLabelHead
from panpath.wp2_annotation.splits import stratified_split
from panpath.wp2_annotation.ssl import SSLTrainer


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--ft_epochs", type=int, default=80)
    parser.add_argument("--ssl_epochs", type=int, default=0)
    parser.add_argument("--lr", type=float, default=1e-4)
    args = parser.parse_args()

    device = "cuda" if torch.cuda.is_available() else "cpu"
    feat_dir = PROJECT_ROOT / "data/03_processed/features"
    esm = torch.tensor(np.load(feat_dir / "esm_features.npy"), dtype=torch.float32)
    kmer = torch.tensor(np.load(feat_dir / "kmer_features.npy"), dtype=torch.float32)
    struct = torch.tensor(np.load(feat_dir / "structural_features.npy"), dtype=torch.float32)
    labels = torch.tensor(
        np.load(feat_dir / "labels_product_multilabel.npy"), dtype=torch.long
    )
    label_names = json.load(open(feat_dir / "label_names.json", encoding="utf-8"))
    data = torch.load(
        PROJECT_ROOT / "data/03_processed/pangenome_pyg.pt", weights_only=False
    )
    edge_index, rel_type, num_rel, edge_w = build_relation_edge_index(
        data.edge_index, data.pav, top_k=10
    )
    esm = esm.to(device)
    kmer = kmer.to(device)
    struct = struct.to(device)
    labels = labels.to(device)
    edge_index = edge_index.to(device)
    rel_type = rel_type.to(device)
    edge_w = edge_w.to(device)

    split = stratified_split(labels)
    train_idx = torch.tensor(split["train"], device=device)
    print(
        f"划分 train/val/test: {len(split['train'])}/"
        f"{len(split['val'])}/{len(split['test'])}"
    )

    # 只有 train 节点参与监督，其余位置置为未标注 -1
    train_labels = torch.full_like(labels, -1)
    train_labels[train_idx] = labels[train_idx]

    encoder = PanPathEncoder(
        esm_dim=esm.size(1), kmer_dim=kmer.size(1), struct_dim=struct.size(1),
        hidden_dim=256, num_relations=num_rel, gnn_layers=3, heads=4,
        dropout=0.2, use_hypergraph=True,
    ).to(device)

    if args.ssl_epochs > 0:
        ssl = SSLTrainer(encoder, esm.size(1), esm.size(0)).to(device)
        opt = torch.optim.AdamW(ssl.parameters(), lr=args.lr)
        for _ in range(args.ssl_epochs):
            opt.zero_grad()
            out = ssl(esm, kmer, struct, edge_index, rel_type, edge_w, data.walks)
            out["total"].backward()
            opt.step()

    head = MultiLabelHead(256, labels.size(1)).to(device)
    focal = FocalLoss(gamma=2.0)
    params = list(encoder.parameters()) + list(head.parameters())
    opt = torch.optim.AdamW(params, lr=args.lr, weight_decay=1e-5)
    for _ in range(args.ft_epochs):
        encoder.train()
        head.train()
        opt.zero_grad()
        h = encoder(esm, kmer, struct, edge_index, rel_type, edge_w, data.walks)
        loss = focal(head(h), train_labels)
        loss.backward()
        opt.step()

    encoder.eval()
    head.eval()
    with torch.no_grad():
        h = encoder(esm, kmer, struct, edge_index, rel_type, edge_w, data.walks)
        probs = torch.sigmoid(head(h)).cpu().numpy()

    test_idx = split["test"]
    y_true = labels.cpu().numpy()[test_idx]
    y_score = probs[test_idx]
    y_pred = (y_score >= 0.5).astype(int)

    print("\n=== Test 指标 ===")
    print(
        f"micro-F1 {f1_score(y_true, y_pred, average='micro'):.4f}  "
        f"macro-F1 {f1_score(y_true, y_pred, average='macro'):.4f}  "
        f"mAP {average_precision_score(y_true, y_score, average='macro'):.4f}"
    )
    print(classification_report(y_true, y_pred, target_names=label_names, digits=3, zero_division=0))


if __name__ == "__main__":
    main()
