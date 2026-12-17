"""统一实验运行器：在指定划分上训练并评估，支持 PanPath 消融与 ESM-only。

用法（WSL panpath-ml）示例：
  python src/scripts/run_experiment.py --split mmseqs --variant panpath
  python src/scripts/run_experiment.py --split mmseqs --variant esm_only
  python src/scripts/run_experiment.py --split mmseqs --variant no_hypergraph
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
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, f1_score
from sklearn.multiclass import OneVsRestClassifier
from sklearn.preprocessing import StandardScaler

from panpath.wp2_annotation import build_relation_edge_index
from panpath.wp2_annotation.model import PanPathEncoder
from panpath.wp2_annotation.multilabel import FocalLoss, MultiLabelHead
from panpath.wp2_annotation.splits import mmseqs_split, stratified_split
from panpath.wp2_annotation.ssl import SSLTrainer


def score_dict(y_true, y_score):
    y_pred = (y_score >= 0.5).astype(int)
    return {
        "micro_f1": f1_score(y_true, y_pred, average="micro"),
        "macro_f1": f1_score(y_true, y_pred, average="macro"),
        "mAP": average_precision_score(y_true, y_score, average="macro"),
    }


def tune_thresholds(y_val, score_val):
    """在 val 上为每个类别选使 F1 最大的阈值。"""
    candidates = np.linspace(0.05, 0.95, 19)
    thresholds = np.full(y_val.shape[1], 0.5)
    for j in range(y_val.shape[1]):
        best_t, best_f1 = 0.5, -1.0
        for t in candidates:
            pred = (score_val[:, j] >= t).astype(int)
            f1 = f1_score(y_val[:, j], pred, zero_division=0)
            if f1 > best_f1:
                best_f1, best_t = f1, t
        thresholds[j] = best_t
    return thresholds


def score_dict_tuned(y_true, y_score, thresholds):
    y_pred = (y_score >= thresholds).astype(int)
    return {
        "micro_f1_tuned": f1_score(y_true, y_pred, average="micro"),
        "macro_f1_tuned": f1_score(y_true, y_pred, average="macro"),
        "mAP": average_precision_score(y_true, y_score, average="macro"),
    }


def randomize_graph(edge_index, num_nodes, seed=0):
    g = torch.Generator().manual_seed(seed)
    perm = torch.randperm(edge_index.shape[1], generator=g)
    new_edges = edge_index.clone()
    new_edges[1] = edge_index[1][perm]
    return new_edges


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--split", choices=["random", "mmseqs"], default="mmseqs")
    ap.add_argument(
        "--variant",
        choices=["panpath", "esm_only", "no_hypergraph", "no_cooccur", "random_graph"],
        default="panpath",
    )
    ap.add_argument("--epochs", type=int, default=200)
    ap.add_argument("--ssl_epochs", type=int, default=0)
    ap.add_argument("--tune_threshold", action="store_true")
    ap.add_argument("--lr", type=float, default=1e-3)
    args = ap.parse_args()

    device = "cuda"
    fd = PROJECT_ROOT / "data/03_processed/features"
    esm = torch.tensor(np.load(fd / "esm_features.npy"), dtype=torch.float32)
    kmer = torch.tensor(np.load(fd / "kmer_features.npy"), dtype=torch.float32)
    struct = torch.tensor(np.load(fd / "structural_features.npy"), dtype=torch.float32)
    labels = torch.tensor(
        np.load(fd / "labels_product_multilabel.npy"), dtype=torch.long
    )
    data = torch.load(
        PROJECT_ROOT / "data/03_processed/pangenome_pyg.pt", weights_only=False
    )

    if args.split == "mmseqs":
        tsv = PROJECT_ROOT / "data/03_processed/mmseqs/cluster_cluster.tsv"
        split = mmseqs_split(tsv, labels)
    else:
        split = stratified_split(labels)
    y_np = labels.numpy()

    # ---- ESM-only 基线（CPU 线性，无需神经网络训练）----
    if args.variant == "esm_only":
        tr, va, te = split["train"], split["val"], split["test"]
        sc = StandardScaler().fit(esm.numpy()[tr])
        clf = OneVsRestClassifier(LogisticRegression(max_iter=1000, C=1.0))
        clf.fit(sc.transform(esm.numpy()[tr]), y_np[tr])
        score_te = clf.predict_proba(sc.transform(esm.numpy()[te]))
        res = score_dict(y_np[te], score_te)
        if args.tune_threshold:
            score_va = clf.predict_proba(sc.transform(esm.numpy()[va]))
            thr = tune_thresholds(y_np[va], score_va)
            res.update(score_dict_tuned(y_np[te], score_te, thr))
        print(json.dumps({"split": args.split, "variant": args.variant, **res}, indent=2))
        return

    # ---- 图关系构建（含消融）----
    ei, rt, nr, ew = build_relation_edge_index(
        data.edge_index, data.pav, top_k=10
    )
    use_hyper = args.variant != "no_hypergraph"
    if args.variant == "no_cooccur":
        ei = data.edge_index
        rt = torch.zeros(ei.shape[1], dtype=torch.long)
        nr = 1
        ew = torch.ones(ei.shape[1])
    if args.variant == "random_graph":
        ei = randomize_graph(ei, data.num_nodes)

    esm, kmer, struct, labels = esm.to(device), kmer.to(device), struct.to(device), labels.to(device)
    ei, rt, ew = ei.to(device), rt.to(device), ew.to(device)

    tr_idx = torch.tensor(split["train"], device=device)
    train_labels = torch.full_like(labels, -1)
    train_labels[tr_idx] = labels[tr_idx]

    encoder = PanPathEncoder(
        esm_dim=esm.size(1), kmer_dim=kmer.size(1), struct_dim=struct.size(1),
        hidden_dim=256, num_relations=nr, gnn_layers=3, heads=4,
        dropout=0.2, use_hypergraph=use_hyper,
    ).to(device)

    if args.ssl_epochs > 0:
        ssl = SSLTrainer(encoder, esm.size(1), esm.size(0)).to(device)
        opt = torch.optim.AdamW(ssl.parameters(), lr=args.lr)
        for _ in range(args.ssl_epochs):
            opt.zero_grad()
            out = ssl(esm, kmer, struct, ei, rt, ew, data.walks)
            out["total"].backward()
            opt.step()

    head = MultiLabelHead(256, labels.size(1)).to(device)
    focal = FocalLoss(gamma=2.0)
    opt = torch.optim.AdamW(
        list(encoder.parameters()) + list(head.parameters()),
        lr=args.lr, weight_decay=1e-5,
    )
    for _ in range(args.epochs):
        encoder.train()
        head.train()
        opt.zero_grad()
        h = encoder(esm, kmer, struct, ei, rt, ew, data.walks)
        loss = focal(head(h), train_labels)
        loss.backward()
        opt.step()

    encoder.eval()
    head.eval()
    with torch.no_grad():
        h = encoder(esm, kmer, struct, ei, rt, ew, data.walks)
        probs = torch.sigmoid(head(h)).cpu().numpy()
    te_idx = split["test"]
    res = score_dict(y_np[te_idx], probs[te_idx])
    if args.tune_threshold:
        va_idx = split["val"]
        thr = tune_thresholds(y_np[va_idx], probs[va_idx])
        res.update(score_dict_tuned(y_np[te_idx], probs[te_idx], thr))
    print(json.dumps(
        {"split": args.split, "variant": args.variant, "ssl": args.ssl_epochs, **res},
        indent=2,
    ))


if __name__ == "__main__":
    main()
