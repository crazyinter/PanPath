"""诊断：长训练下 train/test 曲线，判断 PanPath 欠拟合还是架构/过平滑问题。

用法（WSL panpath-ml）：python src/scripts/diagnose_wp2.py --epochs 400
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

import numpy as np
import torch
from sklearn.metrics import average_precision_score, f1_score

from panpath.wp2_annotation import build_relation_edge_index
from panpath.wp2_annotation.model import PanPathEncoder
from panpath.wp2_annotation.multilabel import FocalLoss, MultiLabelHead
from panpath.wp2_annotation.splits import stratified_split


def metrics_at(probs, y, idx):
    yt = y[idx]
    ys = probs[idx]
    yp = (ys >= 0.5).astype(int)
    return (
        f1_score(yt, yp, average="micro"),
        f1_score(yt, yp, average="macro"),
        average_precision_score(yt, ys, average="macro"),
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--epochs", type=int, default=400)
    parser.add_argument("--lr", type=float, default=1e-3)
    args = parser.parse_args()

    device = "cuda"
    fd = PROJECT_ROOT / "data/03_processed/features"
    esm = torch.tensor(np.load(fd / "esm_features.npy"), dtype=torch.float32).to(device)
    kmer = torch.tensor(np.load(fd / "kmer_features.npy"), dtype=torch.float32).to(device)
    struct = torch.tensor(np.load(fd / "structural_features.npy"), dtype=torch.float32).to(device)
    labels = torch.tensor(np.load(fd / "labels_product_multilabel.npy"), dtype=torch.long).to(device)
    data = torch.load(
        PROJECT_ROOT / "data/03_processed/pangenome_pyg.pt", weights_only=False
    )
    ei, rt, nr, ew = build_relation_edge_index(data.edge_index, data.pav, top_k=10)
    ei, rt, ew = ei.to(device), rt.to(device), ew.to(device)

    split = stratified_split(labels)
    tr_idx = torch.tensor(split["train"], device=device)
    train_labels = torch.full_like(labels, -1)
    train_labels[tr_idx] = labels[tr_idx]
    y_np = labels.cpu().numpy()

    encoder = PanPathEncoder(
        esm_dim=esm.size(1), kmer_dim=kmer.size(1), struct_dim=struct.size(1),
        hidden_dim=256, num_relations=nr, gnn_layers=3, heads=4,
        dropout=0.2, use_hypergraph=True,
    ).to(device)
    head = MultiLabelHead(256, labels.size(1)).to(device)
    focal = FocalLoss(gamma=2.0)
    opt = torch.optim.AdamW(
        list(encoder.parameters()) + list(head.parameters()),
        lr=args.lr, weight_decay=1e-5,
    )

    for ep in range(1, args.epochs + 1):
        encoder.train()
        head.train()
        opt.zero_grad()
        h = encoder(esm, kmer, struct, ei, rt, ew, data.walks)
        loss = focal(head(h), train_labels)
        loss.backward()
        opt.step()
        if ep % 50 == 0 or ep == 1:
            encoder.eval()
            head.eval()
            with torch.no_grad():
                h = encoder(esm, kmer, struct, ei, rt, ew, data.walks)
                probs = torch.sigmoid(head(h)).cpu().numpy()
            trm = metrics_at(probs, y_np, split["train"])
            tem = metrics_at(probs, y_np, split["test"])
            print(
                f"ep {ep:4d} loss {loss.item():.4f} | "
                f"TRAIN micro {trm[0]:.3f} macro {trm[1]:.3f} mAP {trm[2]:.3f} | "
                f"TEST micro {tem[0]:.3f} macro {tem[1]:.3f} mAP {tem[2]:.3f}"
            )


if __name__ == "__main__":
    main()
