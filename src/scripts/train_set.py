"""集合级训练与评估：RGP 基因组岛功能多标签分类。

按 spot 分组划分（同一插入热点整体分配，防泄漏），联合训练
PanPathEncoder（节点表示）+ SetEncoder（集合池化）+ 多标签头。

用法（WSL panpath-ml）：
  python src/scripts/train_set.py --epochs 120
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
from sklearn.metrics import average_precision_score, f1_score, classification_report

from panpath.wp2_annotation import build_relation_edge_index
from panpath.wp2_annotation.model import PanPathEncoder
from panpath.wp2_annotation.multilabel import FocalLoss, MultiLabelHead
from panpath.wp2_annotation.set_encoder import SetEncoder, collate_sets


def group_split(samples, ratios=(0.7, 0.15, 0.15), seed=42):
    """按 spot 分组整体划分，仅在已标注样本上评估。"""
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
    ap = argparse.ArgumentParser()
    ap.add_argument("--epochs", type=int, default=120)
    ap.add_argument("--batch_size", type=int, default=32)
    ap.add_argument("--lr", type=float, default=3e-4)
    ap.add_argument("--no_hypergraph", action="store_true")
    ap.add_argument("--no_pma", action="store_true")
    ap.add_argument("--no_cooccur", action="store_true")
    ap.add_argument("--random_graph", action="store_true")
    args = ap.parse_args()

    device = "cuda"
    fd = PROJECT_ROOT / "data/03_processed/features"
    esm = torch.tensor(np.load(fd / "esm_features.npy"), dtype=torch.float32).to(device)
    kmer = torch.tensor(np.load(fd / "kmer_features.npy"), dtype=torch.float32).to(device)
    struct = torch.tensor(np.load(fd / "structural_features.npy"), dtype=torch.float32).to(device)
    data = torch.load(
        PROJECT_ROOT / "data/03_processed/pangenome_pyg.pt", weights_only=False
    )
    ei, rt, nr, ew = build_relation_edge_index(data.edge_index, data.pav, top_k=10)
    if args.no_cooccur:
        ei, rt, nr, ew = (
            data.edge_index,
            torch.zeros(data.edge_index.shape[1], dtype=torch.long),
            1,
            torch.ones(data.edge_index.shape[1]),
        )
    if args.random_graph:
        perm = torch.randperm(ei.shape[1])
        ei = ei.clone()
        ei[1] = ei[1][perm]
    ei, rt, ew = ei.to(device), rt.to(device), ew.to(device)

    samples = torch.load(
        PROJECT_ROOT / "data/03_processed/set_dataset/rgp_sets.pt"
    )
    label_names = json.load(open(
        PROJECT_ROOT / "data/03_processed/set_dataset/set_label_names.json",
        encoding="utf-8",
    ))
    split = group_split(samples)
    # 只在已标注样本上训练与评估
    split = {
        k: [s for s in v if s["label"][0] >= 0] for k, v in split.items()
    }
    tr, te = split["train"], split["test"]
    print(f"集合划分 train/val/test: {len(tr)}/{len(split['val'])}/{len(te)}")

    node_encoder = PanPathEncoder(
        esm_dim=esm.size(1), kmer_dim=kmer.size(1), struct_dim=struct.size(1),
        hidden_dim=256, num_relations=nr, gnn_layers=3, heads=4,
        dropout=0.2, use_hypergraph=not args.no_hypergraph,
    ).to(device)
    set_encoder = SetEncoder(
        256, heads=4, dropout=0.2, mean_pool=args.no_pma
    ).to(device)
    head = MultiLabelHead(256, len(label_names)).to(device)
    focal = FocalLoss(gamma=2.0)
    params = (
        list(node_encoder.parameters())
        + list(set_encoder.parameters())
        + list(head.parameters())
    )
    opt = torch.optim.AdamW(params, lr=args.lr, weight_decay=1e-5)
    scheduler = torch.optim.lr_scheduler.CosineAnnealingLR(
        opt, T_max=args.epochs, eta_min=1e-6
    )

    def eval_map(subset):
        member_batch, pad = collate_sets(subset, device)
        with torch.no_grad():
            node_h = node_encoder(esm, kmer, struct, ei, rt, ew, data.walks)
            set_h = set_encoder(node_h, member_batch, pad)
            probs = torch.sigmoid(head(set_h)).cpu().numpy()
        yt = np.array([s["label"] for s in subset])
        return average_precision_score(yt, probs, average="macro")

    for ep in range(1, args.epochs + 1):
        node_encoder.train(); set_encoder.train(); head.train()
        rng = np.random.default_rng(ep)
        order = rng.permutation(len(tr))
        losses = []
        for b in range(0, len(tr), args.batch_size):
            batch = [tr[i] for i in order[b : b + args.batch_size]]
            member_batch, pad = collate_sets(batch, device)
            opt.zero_grad()
            node_h = node_encoder(
                esm, kmer, struct, ei, rt, ew, data.walks
            )
            set_h = set_encoder(node_h, member_batch, pad)
            y = torch.tensor(
                np.array([s["label"] for s in batch]), dtype=torch.long
            ).to(device)
            loss = focal(head(set_h), y)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(params, 5.0)
            opt.step()
            losses.append(loss.item())
        scheduler.step()
        if ep % 20 == 0 or ep == 1:
            va_map = eval_map(split["val"])
            print(
                f"epoch {ep:3d} focal {np.mean(losses):.4f} val_mAP {va_map:.4f}"
            )

    # ---- 评估 ----
    node_encoder.eval(); set_encoder.eval(); head.eval()
    member_batch, pad = collate_sets(te, device)
    with torch.no_grad():
        node_h = node_encoder(esm, kmer, struct, ei, rt, ew, data.walks)
        set_h = set_encoder(node_h, member_batch, pad)
        probs = torch.sigmoid(head(set_h)).cpu().numpy()
    y_true = np.array([s["label"] for s in te])
    y_pred = (probs >= 0.5).astype(int)
    print("\n=== 集合 Test 指标 ===")
    print(
        f"micro-F1 {f1_score(y_true, y_pred, average='micro'):.4f}  "
        f"macro-F1 {f1_score(y_true, y_pred, average='macro'):.4f}  "
        f"mAP {average_precision_score(y_true, probs, average='macro'):.4f}"
    )
    print(classification_report(
        y_true, y_pred, target_names=label_names, digits=3, zero_division=0
    ))


if __name__ == "__main__":
    main()
