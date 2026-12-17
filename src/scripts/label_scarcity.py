"""标签稀疏度实验：训练标签从 5% 到 100%，对比 PanPath 与 ESM-only。

预期在低标签比例下，图传播让 PanPath 显著优于孤立的 ESM 分类器，
刻画标注资源受限时图结构的真实价值。固定 test 集与下采样子集，保证公平。

用法（WSL panpath-ml）：python src/scripts/label_scarcity.py
"""
from __future__ import annotations

import csv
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

from panpath.wp2_annotation import build_relation_edge_index
from panpath.wp2_annotation.model import PanPathEncoder
from panpath.wp2_annotation.multilabel import FocalLoss, MultiLabelHead
from panpath.wp2_annotation.splits import mmseqs_split

RATIOS = [0.05, 0.10, 0.20, 0.40, 0.70, 1.0]
EPOCHS = 150
SEED = 42


def metrics(y_true, y_score):
    y_pred = (y_score >= 0.5).astype(int)
    return (
        f1_score(y_true, y_pred, average="micro"),
        f1_score(y_true, y_pred, average="macro"),
        average_precision_score(y_true, y_score, average="macro"),
    )


def train_panpath(esm, kmer, struct, ei, rt, ew, nr, walks,
                  train_labels, labels_dim, device):
    encoder = PanPathEncoder(
        esm_dim=esm.size(1), kmer_dim=kmer.size(1), struct_dim=struct.size(1),
        hidden_dim=256, num_relations=nr, gnn_layers=3, heads=4,
        dropout=0.2, use_hypergraph=True,
    ).to(device)
    head = MultiLabelHead(256, labels_dim).to(device)
    focal = FocalLoss(gamma=2.0)
    opt = torch.optim.AdamW(
        list(encoder.parameters()) + list(head.parameters()),
        lr=1e-3, weight_decay=1e-5,
    )
    for _ in range(EPOCHS):
        encoder.train()
        head.train()
        opt.zero_grad()
        h = encoder(esm, kmer, struct, ei, rt, ew, walks)
        loss = focal(head(h), train_labels)
        loss.backward()
        opt.step()
    encoder.eval()
    head.eval()
    with torch.no_grad():
        h = encoder(esm, kmer, struct, ei, rt, ew, walks)
        return torch.sigmoid(head(h)).cpu().numpy()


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

    rng = np.random.default_rng(SEED)
    rows = []
    for ratio in RATIOS:
        keep_num = max(1, int(round(len(tr) * ratio)))
        kept = rng.choice(tr, size=keep_num, replace=False)

        # PanPath：只保留采样到的 train 标签
        train_labels = torch.full_like(labels_d, -1)
        kept_t = torch.tensor(kept, device=device)
        train_labels[kept_t] = labels_d[kept_t]
        pp = train_panpath(
            esm, kmer, struct, ei, rt, ew, nr, data.walks,
            train_labels, labels.size(1), device,
        )
        pp_m = metrics(y_np[te], pp[te])

        # ESM-only：同样的采样标签
        sc = StandardScaler().fit(esm_np[kept])
        clf = OneVsRestClassifier(LogisticRegression(max_iter=1000, C=1.0))
        clf.fit(sc.transform(esm_np[kept]), y_np[kept])
        es_m = metrics(
            y_np[te], clf.predict_proba(sc.transform(esm_np[te]))
        )
        rows.append([ratio, *pp_m, *es_m])
        print(
            f"标签 {ratio:4.0%} | PanPath micro {pp_m[0]:.3f} macro {pp_m[1]:.3f} mAP {pp_m[2]:.3f} "
            f"|| ESM micro {es_m[0]:.3f} macro {es_m[1]:.3f} mAP {es_m[2]:.3f}"
        )

    out = PROJECT_ROOT / "data/05_results/label_scarcity.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow([
            "label_ratio", "pp_micro", "pp_macro", "pp_mAP",
            "esm_micro", "esm_macro", "esm_mAP",
        ])
        w.writerows(rows)
    print(f"已保存 {out}")


if __name__ == "__main__":
    main()
