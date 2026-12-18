"""WP2-308 集合级训练与组件消融：RGP 基因组岛功能多标签分类。

模型变体（variant）：
  full        节点 GNN（骨架+稳健共现+超图）+ 集合 Transformer + PMA
  no_hyper    节点去掉超图
  no_cooccur  节点仅骨架关系
  no_pma      节点 full，集合用 mean pooling（去集合注意力/PMA）
  no_graph    节点用融合 MLP（无 GNN）+ 集合 Transformer + PMA
  esm_mean    成员 ESM 平均 + 逻辑回归（经典无图基线，CPU）

按 spot 分组整体划分（同一插入热点不跨集合，防泄漏），多种子。
用法（WSL panpath-ml）：
  python src/scripts/train_set_308.py --epochs 100 --seeds 11 22 33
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
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, f1_score
from sklearn.multiclass import OneVsRestClassifier
from sklearn.preprocessing import StandardScaler

from panpath.features import GatedFusion
from panpath.wp2_annotation import build_relation_edge_index_robust
from panpath.wp2_annotation.model import PanPathEncoder
from panpath.wp2_annotation.multilabel import FocalLoss, MultiLabelHead
from panpath.wp2_annotation.set_encoder import SetEncoder, collate_sets

PROC = PROJECT_ROOT / "data/03_processed"
FEAT = PROC / "features_308"
RESULTS = PROJECT_ROOT / "data/05_results/wp2_308_set"
HIDDEN = 256
VARIANTS = ["full", "no_hyper", "no_cooccur", "no_pma", "no_graph", "esm_mean"]


class MLPFusionEncoder(nn.Module):
    """门控融合 + 残差 MLP，无图传播。"""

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


def group_split(samples, ratios=(0.7, 0.15, 0.15), seed=42):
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


def load_inputs(device):
    esm = torch.tensor(np.load(FEAT / "esm_features.npy"), dtype=torch.float32)
    kmer = torch.tensor(np.load(FEAT / "kmer_features.npy"), dtype=torch.float32)
    struct = torch.tensor(np.load(FEAT / "structural_features.npy"),
                          dtype=torch.float32)
    kmer = (kmer - kmer.mean(0)) / (kmer.std(0) + 1e-6)
    struct = (struct - struct.mean(0)) / (struct.std(0) + 1e-6)
    data = torch.load(PROC / "pangenome_pyg_308.pt", weights_only=False)
    rb_ei, rb_rt, rb_nr, rb_w = build_relation_edge_index_robust(
        data.edge_index, data.pav, top_k=10
    )
    sk_rt = torch.zeros(data.edge_index.size(1), dtype=torch.long)
    sk_w = torch.ones(data.edge_index.size(1))
    relations = {
        "robust": (rb_ei, rb_rt, rb_w, rb_nr),
        "skeleton": (data.edge_index, sk_rt, sk_w, 1),
    }
    samples = torch.load(PROC / "set_dataset_308/rgp_sets.pt")
    label_names = json.load(open(PROC / "set_dataset_308/set_label_names.json"))
    tensors = [esm, kmer, struct]
    return (*(t.to(device) for t in tensors), relations, data.walks,
            samples, label_names)


def build_node_encoder(variant, esm_dim, kmer_dim, struct_dim):
    if variant in ("full", "no_pma"):
        return PanPathEncoder(esm_dim, kmer_dim, struct_dim, HIDDEN,
                              num_relations=2, gnn_layers=3, heads=4,
                              use_hypergraph=True)
    if variant == "no_hyper":
        return PanPathEncoder(esm_dim, kmer_dim, struct_dim, HIDDEN,
                              num_relations=2, gnn_layers=3, heads=4,
                              use_hypergraph=False)
    if variant == "no_cooccur":
        return PanPathEncoder(esm_dim, kmer_dim, struct_dim, HIDDEN,
                              num_relations=1, gnn_layers=3, heads=4,
                              use_hypergraph=True)
    if variant == "no_graph":
        return MLPFusionEncoder(esm_dim, kmer_dim, struct_dim, HIDDEN)
    raise ValueError(variant)


def eval_metrics(node_enc, set_enc, head, esm, kmer, struct, rels, walks,
                 subset, device, batch_size=64):
    node_enc.eval(); set_enc.eval(); head.eval()
    with torch.no_grad():
        ei, rt, ew, _ = rels
        node_h = node_enc(esm, kmer, struct, ei.to(device), rt.to(device),
                          ew.to(device), walks)
        probs, yt = [], []
        for b in range(0, len(subset), batch_size):
            mb, pad = collate_sets(subset[b:b + batch_size], device)
            set_h = set_enc(node_h, mb, pad)
            probs.append(torch.sigmoid(head(set_h)).cpu().numpy())
            yt.append(np.array([s["label"] for s in subset[b:b + batch_size]]))
    probs = np.vstack(probs); yt = np.vstack(yt)
    return {
        "micro_f1": f1_score(yt, (probs >= 0.5).astype(int), average="micro"),
        "macro_f1": f1_score(yt, (probs >= 0.5).astype(int), average="macro"),
        "mAP": average_precision_score(yt, probs, average="macro"),
    }, probs, yt


def run_neural(variant, seed, esm, kmer, struct, rels, walks, split,
               label_names, epochs, device):
    torch.manual_seed(seed); np.random.seed(seed)
    rel_key = "skeleton" if variant == "no_cooccur" else "robust"
    rels_v = rels[rel_key]
    node_enc = build_node_encoder(
        variant, esm.size(1), kmer.size(1), struct.size(1)).to(device)
    mean_pool = variant == "no_pma"
    set_enc = SetEncoder(HIDDEN, heads=4, mean_pool=mean_pool).to(device)
    head = MultiLabelHead(HIDDEN, len(label_names)).to(device)
    focal = FocalLoss(gamma=2.0)
    params = list(node_enc.parameters()) + list(set_enc.parameters()) + \
        list(head.parameters())
    opt = torch.optim.AdamW(params, lr=3e-4, weight_decay=1e-5)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs,
                                                       eta_min=1e-6)
    tr, va, te = split["train"], split["val"], split["test"]
    best_val, best_state, patience = -1, None, 0

    for ep in range(1, epochs + 1):
        node_enc.train(); set_enc.train(); head.train()
        opt.zero_grad()
        ei, rt, ew, _ = rels_v
        node_h = node_enc(esm, kmer, struct, ei.to(device), rt.to(device),
                          ew.to(device), walks)
        order = np.random.default_rng(ep).permutation(len(tr))
        total_loss = 0.0
        for b in range(0, len(tr), 64):
            idx = order[b:b + 64]
            batch = [tr[i] for i in idx]
            mb, pad = collate_sets(batch, device)
            set_h = set_enc(node_h, mb, pad)
            y = torch.tensor(np.array([s["label"] for s in batch]),
                             dtype=torch.long, device=device)
            total_loss = total_loss + focal(head(set_h), y)
        total_loss.backward()
        nn.utils.clip_grad_norm_(params, 5.0)
        opt.step(); sched.step()

        vm, _, _ = eval_metrics(node_enc, set_enc, head, esm, kmer, struct,
                                rels_v, walks, va, device)
        if vm["micro_f1"] > best_val:
            best_val = vm["micro_f1"]
            best_state = {k: v.detach().cpu().clone()
                          for k, v in node_enc.state_dict().items()}
            patience = 0
        else:
            patience += 1
            if patience >= 20:
                break

    node_enc.load_state_dict(best_state)
    tm, _, _ = eval_metrics(node_enc, set_enc, head, esm, kmer, struct,
                            rels_v, walks, te, device)
    return tm


def run_esm_mean(esm_np, split, seed):
    def vectors(subset):
        X, y = [], []
        for s in subset:
            m = np.array(s["members"])
            X.append(esm_np[m].mean(0)); y.append(s["label"])
        return np.array(X), np.array(y)
    Xtr, ytr = vectors(split["train"])
    Xte, yte = vectors(split["test"])
    sc = StandardScaler().fit(Xtr)
    clf = OneVsRestClassifier(LogisticRegression(max_iter=1000, C=1.0))
    clf.fit(sc.transform(Xtr), ytr)
    p = clf.predict_proba(sc.transform(Xte))
    return {
        "micro_f1": f1_score(yte, (p >= 0.5).astype(int), average="micro"),
        "macro_f1": f1_score(yte, (p >= 0.5).astype(int), average="macro"),
        "mAP": average_precision_score(yte, p, average="macro"),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--epochs", type=int, default=100)
    ap.add_argument("--seeds", type=int, nargs="+", default=[11, 22, 33])
    ap.add_argument("--variants", nargs="+", default=VARIANTS)
    args = ap.parse_args()
    device = "cuda" if torch.cuda.is_available() else "cpu"
    RESULTS.mkdir(parents=True, exist_ok=True)

    esm, kmer, struct, rels, walks, samples, label_names = load_inputs(device)
    split0 = group_split(samples)
    split = {k: [s for s in v if s["label"][0] >= 0]
             for k, v in split0.items()}
    print(f"spot 划分 train/val/test: {len(split['train'])}/"
          f"{len(split['val'])}/{len(split['test'])}")
    esm_np = np.load(FEAT / "esm_features.npy")

    rows, summary = [], {}
    for variant in args.variants:
        seed_metrics = []
        for seed in args.seeds:
            if variant == "esm_mean":
                m = run_esm_mean(esm_np, split, seed)
            else:
                m = run_neural(variant, seed, esm, kmer, struct, rels, walks,
                               split, label_names, args.epochs, device)
            seed_metrics.append(m)
            rows.append({"variant": variant, "seed": seed, **m})
            print(f"{variant:10s} seed={seed:<3d} " +
                  " ".join(f"{k}={v:.4f}" for k, v in m.items()))
        summary[variant] = {
            k: [float(np.mean([mm[k] for mm in seed_metrics])),
                float(np.std([mm[k] for mm in seed_metrics]))]
            for k in seed_metrics[0]
        }

    with open(RESULTS / "set_ablation_runs.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    with open(RESULTS / "set_ablation_summary.json", "w") as fh:
        json.dump(summary, fh, indent=2)

    print("\n=== 汇总（mean ± std）===")
    for v, agg in summary.items():
        print(f"{v:10s} microF1 {agg['micro_f1'][0]:.4f}±{agg['micro_f1'][1]:.4f} "
              f"macroF1 {agg['macro_f1'][0]:.4f} mAP {agg['mAP'][0]:.4f}")


if __name__ == "__main__":
    main()
