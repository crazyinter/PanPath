"""WP2 训练：自监督预训练 + 多标签功能微调（单图全图训练）。

用法（WSL panpath-ml）：
  python src/scripts/train_wp2.py --ssl_epochs 20 --ft_epochs 60
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

import numpy as np
import torch

from panpath.wp2_annotation import build_relation_edge_index
from panpath.wp2_annotation.model import PanPathEncoder
from panpath.wp2_annotation.multilabel import FocalLoss, MultiLabelHead
from panpath.wp2_annotation.ssl import SSLTrainer


def load_inputs(device: str):
    feat_dir = PROJECT_ROOT / "data/03_processed/features"
    esm = torch.tensor(
        np.load(feat_dir / "esm_features.npy"), dtype=torch.float32
    )
    kmer = torch.tensor(
        np.load(feat_dir / "kmer_features.npy"), dtype=torch.float32
    )
    struct = torch.tensor(
        np.load(feat_dir / "structural_features.npy"), dtype=torch.float32
    )
    labels = torch.tensor(
        np.load(feat_dir / "labels_product_multilabel.npy"), dtype=torch.long
    )
    data = torch.load(
        PROJECT_ROOT / "data/03_processed/pangenome_pyg.pt",
        weights_only=False,
    )
    edge_index, rel_type, num_rel, edge_w = build_relation_edge_index(
        data.edge_index, data.pav, top_k=10
    )
    tensors = [
        esm, kmer, struct, labels, edge_index, rel_type, edge_w,
    ]
    return (
        *(t.to(device) for t in tensors),
        num_rel, data.walks,
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--ssl_epochs", type=int, default=20)
    parser.add_argument("--ft_epochs", type=int, default=60)
    parser.add_argument("--lr", type=float, default=1e-4)
    args = parser.parse_args()

    device = "cuda" if torch.cuda.is_available() else "cpu"
    (
        esm, kmer, struct, labels, edge_index, rel_type, edge_w,
        num_rel, walks,
    ) = load_inputs(device)

    encoder = PanPathEncoder(
        esm_dim=esm.size(1),
        kmer_dim=kmer.size(1),
        struct_dim=struct.size(1),
        hidden_dim=256,
        num_relations=num_rel,
        gnn_layers=3,
        heads=4,
        dropout=0.2,
        use_hypergraph=True,
    ).to(device)

    # ---- 自监督预训练 ----
    if args.ssl_epochs > 0:
        ssl = SSLTrainer(
            encoder, target_dim=esm.size(1), num_nodes=esm.size(0)
        ).to(device)
        opt = torch.optim.AdamW(ssl.parameters(), lr=args.lr, weight_decay=1e-5)
        print("=== 自监督预训练 ===")
        for epoch in range(1, args.ssl_epochs + 1):
            opt.zero_grad()
            out = ssl(
                esm, kmer, struct, edge_index, rel_type, edge_w, walks
            )
            out["total"].backward()
            torch.nn.utils.clip_grad_norm_(ssl.parameters(), 5.0)
            opt.step()
            if epoch % 5 == 0 or epoch == 1:
                print(
                    f"epoch {epoch:3d} total {out['total'].item():.4f} "
                    f"mgm {out['mgm'].item():.4f} path {out['path'].item():.4f} "
                    f"con {out['contrast'].item():.4f}"
                )

    # ---- 多标签微调 ----
    head = MultiLabelHead(256, labels.size(1), dropout=0.2).to(device)
    focal = FocalLoss(gamma=2.0)
    params = list(encoder.parameters()) + list(head.parameters())
    opt = torch.optim.AdamW(params, lr=args.lr, weight_decay=1e-5)
    print("=== 多标签微调 ===")
    for epoch in range(1, args.ft_epochs + 1):
        encoder.train()
        head.train()
        opt.zero_grad()
        h = encoder(
            esm, kmer, struct, edge_index, rel_type, edge_w, walks
        )
        logits = head(h)
        loss = focal(logits, labels)
        loss.backward()
        torch.nn.utils.clip_grad_norm_(params, 5.0)
        opt.step()
        if epoch % 10 == 0 or epoch == 1:
            print(f"epoch {epoch:3d} focal {loss.item():.4f}")

    ckpt_dir = PROJECT_ROOT / "data/04_checkpoints"
    ckpt_dir.mkdir(parents=True, exist_ok=True)
    torch.save(
        {"encoder": encoder.state_dict(), "head": head.state_dict()},
        ckpt_dir / "panpath_wp2.pt",
    )
    print(f"模型已保存到 {ckpt_dir / 'panpath_wp2.pt'}")


if __name__ == "__main__":
    main()
