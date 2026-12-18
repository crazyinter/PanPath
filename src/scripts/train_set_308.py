"""WP2-308 集合级训练与组件消融（两阶段，高效）。

阶段 A：对每个节点变体，用节点级真实标签训练节点编码器，得到冻结的
节点功能表示（22319×256）；阶段 B：节点表示冻结，只训练轻量
SetEncoder + 多标签头做 RGP 五分类，无 GNN，显存小、速度快。

配置（config）：
  full_pma / full_mean   完整节点表示（稳健共现+超图），PMA 或 mean
  no_hyper_pma           节点去超图
  no_cooccur_pma         节点仅骨架
  no_graph_pma           节点融合 MLP（无 GNN）
  esm_mean               成员 ESM 原始平均 + 逻辑回归（经典无图基线）

按 spot 分组整体划分防泄漏，多种子。用法（WSL panpath-ml）：
  python src/scripts/train_set_308.py --node_epochs 100 --set_epochs 60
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
CONFIGS = ["full_pma", "full_mean", "no_hyper_pma", "no_cooccur_pma",
           "no_graph_pma", "esm_mean"]
NODE_VARIANTS = {
    "full": ("robust", True, 2),
    "no_hyper": ("robust", False, 2),
    "no_cooccur": ("skeleton", True, 1),
    "no_graph": (None, None, None),
}


class MLPFusionEncoder(nn.Module):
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


def build_node_encoder(variant, esm_dim, kmer_dim, struct_dim):
    rel_key, hyper, nrel = NODE_VARIANTS[variant]
    if variant == "no_graph":
        return MLPFusionEncoder(esm_dim, kmer_dim, struct_dim, HIDDEN), None
    enc = PanPathEncoder(esm_dim, kmer_dim, struct_dim, HIDDEN,
                         num_relations=nrel, gnn_layers=3, heads=4,
                         use_hypergraph=hyper)
    return enc, rel_key


def train_node_repr(variant, seed, esm, kmer, struct, node_labels, rels,
                    walks, device, epochs):
    torch.manual_seed(seed); np.random.seed(seed)
    enc, rel_key = build_node_encoder(
        variant, esm.size(1), kmer.size(1), struct.size(1))
    enc = enc.to(device)
    head = MultiLabelHead(HIDDEN, node_labels.size(1)).to(device)
    focal = FocalLoss(gamma=2.0)
    params = list(enc.parameters()) + list(head.parameters())
    opt = torch.optim.AdamW(params, lr=1e-4, weight_decay=1e-5)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)
    if rel_key is not None:
        ei, rt, _, ew = rels[rel_key]
        ei, rt, ew = ei.to(device), rt.to(device), ew.to(device)
    else:
        ei = rt = ew = None
    for _ in range(epochs):
        enc.train(); head.train(); opt.zero_grad()
        h = enc(esm, kmer, struct, ei, rt, ew, walks)
        loss = focal(head(h), node_labels)
        loss.backward()
        nn.utils.clip_grad_norm_(params, 5.0)
        opt.step(); sched.step()
    enc.eval()
    with torch.no_grad():
        repr_h = enc(esm, kmer, struct, ei, rt, ew, walks)
    return repr_h.detach()


def evaluate(node_repr, set_enc, head, subset, device, batch_size=128):
    set_enc.eval(); head.eval()
    probs, yt = [], []
    with torch.no_grad():
        for b in range(0, len(subset), batch_size):
            mb, pad = collate_sets(subset[b:b + batch_size], device)
            set_h = set_enc(node_repr, mb, pad)
            probs.append(torch.sigmoid(head(set_h)).cpu().numpy())
            yt.append(np.array([s["label"] for s in subset[b:b + batch_size]]))
    probs = np.vstack(probs); yt = np.vstack(yt)
    return {
        "micro_f1": f1_score(yt, (probs >= 0.5).astype(int), average="micro"),
        "macro_f1": f1_score(yt, (probs >= 0.5).astype(int), average="macro"),
        "mAP": average_precision_score(yt, probs, average="macro"),
    }


def train_set(node_repr, seed, split, mean_pool, device, epochs):
    torch.manual_seed(seed); np.random.seed(seed)
    tr, va, te = split["train"], split["val"], split["test"]
    set_enc = SetEncoder(HIDDEN, heads=4, mean_pool=mean_pool).to(device)
    head = MultiLabelHead(HIDDEN, 5).to(device)
    focal = FocalLoss(gamma=2.0)
    params = list(set_enc.parameters()) + list(head.parameters())
    opt = torch.optim.AdamW(params, lr=3e-4, weight_decay=1e-5)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs,
                                                       eta_min=1e-6)
    best_val, best_state, patience = -1, None, 0
    for ep in range(1, epochs + 1):
        set_enc.train(); head.train()
        order = np.random.default_rng(ep).permutation(len(tr))
        for b in range(0, len(tr), 128):
            batch = [tr[i] for i in order[b:b + 128]]
            mb, pad = collate_sets(batch, device)
            set_h = set_enc(node_repr, mb, pad)
            y = torch.tensor(np.array([s["label"] for s in batch]),
                             dtype=torch.long, device=device)
            opt.zero_grad()
            focal(head(set_h), y).backward()
            nn.utils.clip_grad_norm_(params, 5.0)
            opt.step()
        sched.step()
        if ep % 5 == 0 or ep == epochs:
            vm = evaluate(node_repr, set_enc, head, va, device)
            if vm["micro_f1"] > best_val:
                best_val = vm["micro_f1"]
                best_state = {k: v.detach().cpu().clone()
                              for k, v in set_enc.state_dict().items()}
                patience = 0
            else:
                patience += 1
                if patience >= 8:
                    break
    set_enc.load_state_dict(best_state)
    return evaluate(node_repr, set_enc, head, te, device)


def run_esm_mean(esm_np, split):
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
    ap.add_argument("--node_epochs", type=int, default=100)
    ap.add_argument("--set_epochs", type=int, default=60)
    ap.add_argument("--seeds", type=int, nargs="+", default=[11, 22, 33])
    ap.add_argument("--configs", nargs="+", default=CONFIGS)
    args = ap.parse_args()
    device = "cuda" if torch.cuda.is_available() else "cpu"
    RESULTS.mkdir(parents=True, exist_ok=True)

    esm = torch.tensor(np.load(FEAT / "esm_features.npy")).to(device)
    kmer = torch.tensor(np.load(FEAT / "kmer_features.npy"))
    struct = torch.tensor(np.load(FEAT / "structural_features.npy"))
    kmer = ((kmer - kmer.mean(0)) / (kmer.std(0) + 1e-6)).to(device)
    struct = ((struct - struct.mean(0)) / (struct.std(0) + 1e-6)).to(device)
    node_labels = torch.tensor(np.load(FEAT / "functional_labels.npy"),
                               dtype=torch.long).to(device)
    data = torch.load(PROC / "pangenome_pyg_308.pt", weights_only=False)
    rb = build_relation_edge_index_robust(data.edge_index, data.pav, top_k=10)
    sk = (data.edge_index,
          torch.zeros(data.edge_index.size(1), dtype=torch.long),
          1,
          torch.ones(data.edge_index.size(1)))
    rels = {"robust": rb, "skeleton": sk}

    samples = torch.load(PROC / "set_dataset_308/rgp_sets.pt")
    split0 = group_split(samples)
    split = {k: [s for s in v if s["label"][0] >= 0]
             for k, v in split0.items()}
    print(f"spot 划分 train/val/test: {len(split['train'])}/"
          f"{len(split['val'])}/{len(split['test'])}")
    esm_np = np.load(FEAT / "esm_features.npy")

    # 阶段 A：每个节点变体训练一次表示（同变体跨 seed 独立，保证可复现）
    repr_cache = {}
    rows, summary = [], {}
    for cfg in args.configs:
        seed_metrics = []
        for seed in args.seeds:
            if cfg == "esm_mean":
                m = run_esm_mean(esm_np, split)
            else:
                cfg_to_node = {
                    "full_pma": "full", "full_mean": "full",
                    "no_hyper_pma": "no_hyper",
                    "no_cooccur_pma": "no_cooccur",
                    "no_graph_pma": "no_graph",
                }
                node_variant = cfg_to_node[cfg]
                mean_pool = cfg.endswith("mean")
                key = (node_variant, seed)
                if key not in repr_cache:
                    repr_cache[key] = train_node_repr(
                        node_variant, seed, esm, kmer, struct, node_labels,
                        rels, data.walks, device, args.node_epochs)
                m = train_set(repr_cache[key], seed, split, mean_pool,
                              device, args.set_epochs)
            seed_metrics.append(m)
            rows.append({"config": cfg, "seed": seed, **m})
            print(f"{cfg:14s} seed={seed:<3d} " +
                  " ".join(f"{k}={v:.4f}" for k, v in m.items()), flush=True)
        summary[cfg] = {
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
    for c, agg in summary.items():
        print(f"{c:14s} microF1 {agg['micro_f1'][0]:.4f}±{agg['micro_f1'][1]:.4f} "
              f"macroF1 {agg['macro_f1'][0]:.4f} mAP {agg['mAP'][0]:.4f}")


if __name__ == "__main__":
    main()
