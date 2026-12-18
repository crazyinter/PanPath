"""WP2-308 大图重训与组件消融：真实标签上的 transductive 多标签节点分类。

模型变体（variant）：
  full            门控融合 + 双关系 R-PGAT + 超图 Transformer（完整 PanPath）
  no_hyper        去掉超图 Transformer
  no_cooccur      去掉 PPMI 共现关系，仅保留骨架邻接
  no_graph_fusion 门控融合后接 MLP，不做任何图传播（图整体消融）
  esm_only        仅 ESM-2 特征 + MLP（多模态融合消融）

每个变体跑多个种子，数据划分固定以保证公平。输出 test 指标汇总 CSV/JSON。
用法（WSL panpath-ml）：
  python src/scripts/train_wp2_308.py --epochs 120 --seeds 11 22 33
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

import numpy as np
import torch
from torch import nn
from sklearn.metrics import average_precision_score, f1_score

from panpath.features import GatedFusion
from panpath.wp2_annotation import (
    build_relation_edge_index,
    build_relation_edge_index_robust,
)
from panpath.wp2_annotation.model import PanPathEncoder
from panpath.wp2_annotation.multilabel import FocalLoss, MultiLabelHead

PROC = PROJECT_ROOT / "data/03_processed"
FEAT = PROC / "features_308"
RESULTS = PROJECT_ROOT / "data/05_results/wp2_308"
HIDDEN = 256
VARIANTS = ["full", "full_robust", "no_hyper", "no_cooccur",
            "no_graph_fusion", "esm_only"]


class MLPFusionEncoder(nn.Module):
    """门控融合 + 残差 MLP，无图传播。forward 签名与 PanPathEncoder 对齐。"""

    def __init__(self, esm_dim, kmer_dim, struct_dim, hidden_dim, dropout=0.2):
        super().__init__()
        self.fusion = GatedFusion(esm_dim, kmer_dim, struct_dim, hidden_dim)
        self.blocks = nn.ModuleList([
            nn.Sequential(nn.Linear(hidden_dim, hidden_dim), nn.GELU(),
                          nn.Dropout(dropout)) for _ in range(2)
        ])
        self.norms = nn.ModuleList([nn.LayerNorm(hidden_dim) for _ in range(2)])

    def forward(self, esm, kmer, struct, edge_index=None, rel_type=None,
                edge_w=None, walks=None):
        h = self.fusion(esm, kmer, struct)
        for block, norm in zip(self.blocks, self.norms):
            h = norm(h + block(h))
        return h


class ESMOnlyEncoder(nn.Module):
    def __init__(self, esm_dim, hidden_dim, dropout=0.2):
        super().__init__()
        self.proj = nn.Linear(esm_dim, hidden_dim)
        self.blocks = nn.ModuleList([
            nn.Sequential(nn.Linear(hidden_dim, hidden_dim), nn.GELU(),
                          nn.Dropout(dropout)) for _ in range(2)
        ])
        self.norms = nn.ModuleList([nn.LayerNorm(hidden_dim) for _ in range(2)])

    def forward(self, esm, kmer=None, struct=None, edge_index=None,
                rel_type=None, edge_w=None, walks=None):
        h = self.proj(esm)
        for block, norm in zip(self.blocks, self.norms):
            h = norm(h + block(h))
        return h


def load_inputs(device):
    esm = torch.tensor(np.load(FEAT / "esm_features.npy"), dtype=torch.float32)
    kmer = torch.tensor(np.load(FEAT / "kmer_features.npy"), dtype=torch.float32)
    struct = torch.tensor(np.load(FEAT / "structural_features.npy"),
                          dtype=torch.float32)
    labels = torch.tensor(np.load(FEAT / "functional_labels.npy"),
                          dtype=torch.long)
    data = torch.load(PROC / "pangenome_pyg_308.pt", weights_only=False)

    # kmer/struct 标准化（ESM 保持原值）
    kmer = (kmer - kmer.mean(0)) / (kmer.std(0) + 1e-6)
    struct = (struct - struct.mean(0)) / (struct.std(0) + 1e-6)

    edge_index, rel_type, num_rel, edge_w = build_relation_edge_index(
        data.edge_index, data.pav, top_k=10
    )
    rb_edge, rb_rel, rb_nrel, rb_w = build_relation_edge_index_robust(
        data.edge_index, data.pav, top_k=10
    )
    sk_rel = torch.zeros(data.edge_index.size(1), dtype=torch.long)
    sk_w = torch.ones(data.edge_index.size(1))
    relations = {
        "both": (edge_index, rel_type, edge_w, num_rel),
        "robust": (rb_edge, rb_rel, rb_w, rb_nrel),
        "skeleton": (data.edge_index, sk_rel, sk_w, 1),
    }
    tensors = [esm, kmer, struct, labels]
    return (*(t.to(device) for t in tensors), relations, data.walks)


def split_labeled(labels, seed=2024):
    labeled = np.where((labels != -1).any(axis=1).cpu().numpy())[0]
    perm = np.random.RandomState(seed).permutation(labeled)
    n = len(perm)
    n_tr, n_va = int(n * 0.6), int(n * 0.2)
    return (perm[:n_tr], perm[n_tr:n_tr + n_va], perm[n_tr + n_va:])


def build_model(variant, esm_dim, kmer_dim, struct_dim, relations):
    if variant in ("full", "full_robust", "no_hyper"):
        return PanPathEncoder(
            esm_dim, kmer_dim, struct_dim, HIDDEN, num_relations=2,
            gnn_layers=3, heads=4, dropout=0.2,
            use_hypergraph=(variant != "no_hyper"),
        )
    if variant == "no_cooccur":
        return PanPathEncoder(
            esm_dim, kmer_dim, struct_dim, HIDDEN, num_relations=1,
            gnn_layers=3, heads=4, dropout=0.2, use_hypergraph=True,
        )
    if variant == "no_graph_fusion":
        return MLPFusionEncoder(esm_dim, kmer_dim, struct_dim, HIDDEN)
    if variant == "esm_only":
        return ESMOnlyEncoder(esm_dim, HIDDEN)
    raise ValueError(variant)


def evaluate(logits, labels, idx):
    prob = torch.sigmoid(logits[idx]).detach().cpu().numpy()
    y = labels[idx].cpu().numpy()
    n_lab = y.shape[1]
    flat_y, flat_p, flat_yp, flat_pp = [], [], [], []
    col_f1, col_ap = [], []
    for j in range(n_lab):
        valid = y[:, j] >= 0
        if valid.sum() == 0:
            continue
        yj, pj = y[valid, j], prob[valid, j]
        flat_y.extend(yj); flat_p.extend((pj >= 0.5).astype(int))
        flat_yp.extend(yj); flat_pp.extend(pj)
        if yj.sum() > 0:
            col_f1.append(f1_score(yj, (pj >= 0.5).astype(int)))
            col_ap.append(average_precision_score(yj, pj))
    return {
        "micro_f1": f1_score(flat_y, flat_p),
        "macro_f1": float(np.mean(col_f1)),
        "micro_auprc": average_precision_score(flat_yp, flat_pp),
        "macro_auprc": float(np.mean(col_ap)),
    }


def run_one(variant, seed, esm, kmer, struct, labels, relations, walks,
            epochs):
    torch.manual_seed(seed); np.random.seed(seed)
    if variant == "no_cooccur":
        rel_key = "skeleton"
    elif variant == "full_robust":
        rel_key = "robust"
    else:
        rel_key = "both"
    edge_index, rel_type, edge_w, _ = relations[rel_key]
    edge_index = edge_index.to(esm.device)
    rel_type = rel_type.to(esm.device)
    edge_w = edge_w.to(esm.device)
    encoder = build_model(
        variant, esm.size(1), kmer.size(1), struct.size(1), relations
    ).to(esm.device)
    head = MultiLabelHead(HIDDEN, labels.size(1), dropout=0.2).to(esm.device)
    focal = FocalLoss(gamma=2.0)
    opt = torch.optim.AdamW(
        list(encoder.parameters()) + list(head.parameters()),
        lr=1e-4, weight_decay=1e-5,
    )
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)

    tr, va, te = split_labeled(labels)
    train_mask = torch.full((labels.size(0),), -1, dtype=torch.long,
                            device=labels.device)
    train_mask[tr] = 0
    cond = (train_mask == 0).unsqueeze(1)
    train_labels = torch.where(cond, labels,
                               torch.full_like(labels, -1))

    best_val, best_state, patience = -1.0, None, 0
    for epoch in range(1, epochs + 1):
        encoder.train(); head.train()
        opt.zero_grad()
        h = encoder(esm, kmer, struct, edge_index, rel_type, edge_w, walks)
        loss = focal(head(h), train_labels)
        loss.backward()
        torch.nn.utils.clip_grad_norm_(
            list(encoder.parameters()) + list(head.parameters()), 5.0)
        opt.step(); sched.step()

        encoder.eval(); head.eval()
        with torch.no_grad():
            h = encoder(esm, kmer, struct, edge_index, rel_type, edge_w, walks)
            val_m = evaluate(head(h), labels, va)
        if val_m["micro_f1"] > best_val:
            best_val = val_m["micro_f1"]
            best_state = {k: v.detach().cpu().clone()
                          for k, v in encoder.state_dict().items()}
            patience = 0
        else:
            patience += 1
            if patience >= 25:
                break

    encoder.load_state_dict(best_state)
    encoder.eval(); head.eval()
    with torch.no_grad():
        h = encoder(esm, kmer, struct, edge_index, rel_type, edge_w, walks)
        test_m = evaluate(head(h), labels, te)
    return test_m, (len(tr), len(va), len(te))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epochs", type=int, default=120)
    parser.add_argument("--seeds", type=int, nargs="+", default=[11, 22, 33])
    parser.add_argument("--variants", nargs="+", default=VARIANTS)
    args = parser.parse_args()

    device = "cuda" if torch.cuda.is_available() else "cpu"
    esm, kmer, struct, labels, relations, walks = load_inputs(device)
    RESULTS.mkdir(parents=True, exist_ok=True)

    tr, va, te = split_labeled(labels)
    print(f"有标签节点划分：train {len(tr)} / val {len(va)} / test {len(te)}")
    global_empty = [j for j in range(labels.size(1))
                    if (labels[:, j] == 1).sum() == 0]
    missing = [j for j in range(labels.size(1))
               if j not in global_empty and (labels[tr, j] == 1).sum() == 0]
    print("全局无正样本列（评估自动跳过）：", global_empty if global_empty else "无")
    print("划分导致 train 缺正样本的列：", missing if missing else "无")

    rows, summary = [], {}
    for variant in args.variants:
        seed_metrics = []
        for seed in args.seeds:
            m, _ = run_one(variant, seed, esm, kmer, struct, labels,
                           relations, walks, args.epochs)
            seed_metrics.append(m)
            rows.append({"variant": variant, "seed": seed, **m})
            print(f"{variant:15s} seed={seed:<3d} " +
                  " ".join(f"{k}={v:.4f}" for k, v in m.items()))
        agg = {}
        for key in seed_metrics[0]:
            vals = [mm[key] for mm in seed_metrics]
            agg[key] = [float(np.mean(vals)), float(np.std(vals))]
        summary[variant] = agg

    with open(RESULTS / "ablation_runs.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    with open(RESULTS / "ablation_summary.json", "w") as fh:
        json.dump(summary, fh, indent=2)

    print("\n=== 汇总（mean ± std）===")
    for variant, agg in summary.items():
        print(f"{variant:15s} microF1 {agg['micro_f1'][0]:.4f}±{agg['micro_f1'][1]:.4f} "
              f"macroF1 {agg['macro_f1'][0]:.4f} "
              f"microAUPRC {agg['micro_auprc'][0]:.4f} "
              f"macroAUPRC {agg['macro_auprc'][0]:.4f}")


if __name__ == "__main__":
    main()
