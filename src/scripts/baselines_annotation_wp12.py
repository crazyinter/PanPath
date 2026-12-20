"""WP12 注释链路外部基线：统一节点/标签/划分下的可复现方法。

基线：
  kmer_only   仅 k-mer 组成特征 + 残差 MLP（无蛋白语言模型、无图）
  fixed_gcn   标准固定 GCN（2 层，对称归一化）作用于 ESM 投影，骨架邻接
  esm_mlp     仅 ESM-2 + 残差 MLP（与 train_wp2_308 的 esm_only 对齐，便于核对）

完整 R-PGAT（full）与各消融结果沿用 data/05_results/wp2_308。
所有方法使用同一固定划分（seed=2024）与同一评估口径，多种子运行。
用法（WSL panpath-ml）：
  python src/scripts/baselines_annotation_wp12.py --seeds 11 22 33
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

from panpath.wp2_annotation.multilabel import FocalLoss, MultiLabelHead

PROC = PROJECT_ROOT / "data/03_processed"
FEAT = PROC / "features_308"
RESULTS = PROJECT_ROOT / "data/05_results/wp12_baseline/annotation"
HIDDEN = 256


class KmerOnlyEncoder(nn.Module):
    def __init__(self, kmer_dim, hidden_dim, dropout=0.2):
        super().__init__()
        self.proj = nn.Linear(kmer_dim, hidden_dim)
        self.blocks = nn.ModuleList([
            nn.Sequential(nn.Linear(hidden_dim, hidden_dim), nn.GELU(),
                          nn.Dropout(dropout)) for _ in range(2)
        ])
        self.norms = nn.ModuleList([nn.LayerNorm(hidden_dim) for _ in range(2)])

    def forward(self, x, adj=None):
        h = self.proj(x)
        for block, norm in zip(self.blocks, self.norms):
            h = norm(h + block(h))
        return h


class ESMMLPEncoder(nn.Module):
    def __init__(self, esm_dim, hidden_dim, dropout=0.2):
        super().__init__()
        self.proj = nn.Linear(esm_dim, hidden_dim)
        self.blocks = nn.ModuleList([
            nn.Sequential(nn.Linear(hidden_dim, hidden_dim), nn.GELU(),
                          nn.Dropout(dropout)) for _ in range(2)
        ])
        self.norms = nn.ModuleList([nn.LayerNorm(hidden_dim) for _ in range(2)])

    def forward(self, x, adj=None):
        h = self.proj(x)
        for block, norm in zip(self.blocks, self.norms):
            h = norm(h + block(h))
        return h


class FixedGCNEncoder(nn.Module):
    """标准固定 GCN：H = A_hat X W，两层，预计算 A_hat。"""

    def __init__(self, in_dim, hidden_dim, dropout=0.2):
        super().__init__()
        self.proj = nn.Linear(in_dim, hidden_dim)
        self.w1 = nn.Linear(hidden_dim, hidden_dim)
        self.w2 = nn.Linear(hidden_dim, hidden_dim)
        self.norm1 = nn.LayerNorm(hidden_dim)
        self.norm2 = nn.LayerNorm(hidden_dim)
        self.drop = nn.Dropout(dropout)

    def forward(self, x, adj):
        h = self.proj(x)
        h = self.norm1(h + self.w1(torch.sparse.mm(adj, h)))
        h = self.drop(h)
        h = self.norm2(h + self.w2(torch.sparse.mm(adj, h)))
        return h


def build_adj(edge_index, num_nodes, device):
    src = edge_index[0]
    dst = edge_index[1]
    ones = torch.ones(src.size(0))
    A = torch.sparse_coo_tensor(
        torch.stack([src, dst]), ones, (num_nodes, num_nodes)
    ).coalesce()
    # A + I
    idx = torch.arange(num_nodes)
    I = torch.sparse_coo_tensor(
        torch.stack([idx, idx]), torch.ones(num_nodes), (num_nodes, num_nodes)
    )
    A = (A + I).coalesce()
    deg = torch.sparse.sum(A, dim=1).to_dense().pow(-0.5)
    d_src = deg[A.indices()[0]]
    d_dst = deg[A.indices()[1]]
    A_hat = torch.sparse_coo_tensor(
        A.indices(), A.values() * d_src * d_dst, (num_nodes, num_nodes)
    ).coalesce()
    return A_hat.to(device)


def load_inputs(device):
    esm = torch.tensor(np.load(FEAT / "esm_features.npy"), dtype=torch.float32)
    kmer = torch.tensor(np.load(FEAT / "kmer_features.npy"), dtype=torch.float32)
    labels = torch.tensor(np.load(FEAT / "functional_labels.npy"),
                         dtype=torch.long)
    data = torch.load(PROC / "pangenome_pyg_308.pt", weights_only=False)
    kmer = (kmer - kmer.mean(0)) / (kmer.std(0) + 1e-6)
    adj = build_adj(data.edge_index, esm.size(0), device)
    return esm.to(device), kmer.to(device), labels.to(device), adj


def split_labeled(labels, seed=2024):
    labeled = np.where((labels != -1).any(axis=1).cpu().numpy())[0]
    perm = np.random.RandomState(seed).permutation(labeled)
    n = len(perm)
    n_tr, n_va = int(n * 0.6), int(n * 0.2)
    return perm[:n_tr], perm[n_tr:n_tr + n_va], perm[n_tr + n_va:]


def evaluate(logits, labels, idx):
    prob = torch.sigmoid(logits[idx]).detach().cpu().numpy()
    y = labels[idx].cpu().numpy()
    flat_y, flat_p, flat_yp, flat_pp = [], [], [], []
    col_f1, col_ap = [], []
    for j in range(y.shape[1]):
        valid = y[:, j] >= 0
        if valid.sum() == 0:
            continue
        yj, pj = y[valid, j], prob[valid, j]
        flat_y.extend(yj)
        flat_p.extend((pj >= 0.5).astype(int))
        flat_yp.extend(yj)
        flat_pp.extend(pj)
        if yj.sum() > 0:
            col_f1.append(f1_score(yj, (pj >= 0.5).astype(int)))
            col_ap.append(average_precision_score(yj, pj))
    return {
        "micro_f1": f1_score(flat_y, flat_p),
        "macro_f1": float(np.mean(col_f1)),
        "micro_auprc": average_precision_score(flat_yp, flat_pp),
        "macro_auprc": float(np.mean(col_ap)),
    }


def run_one(name, seed, esm, kmer, labels, adj, epochs):
    torch.manual_seed(seed)
    np.random.seed(seed)
    if name == "kmer_only":
        encoder = KmerOnlyEncoder(kmer.size(1), HIDDEN)
        x_in = kmer
        use_adj = False
    elif name == "fixed_gcn":
        encoder = FixedGCNEncoder(esm.size(1), HIDDEN)
        x_in = esm
        use_adj = True
    elif name == "esm_mlp":
        encoder = ESMMLPEncoder(esm.size(1), HIDDEN)
        x_in = esm
        use_adj = False
    else:
        raise ValueError(name)
    encoder = encoder.to(esm.device)
    head = MultiLabelHead(HIDDEN, labels.size(1)).to(esm.device)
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
    train_labels = torch.where(cond, labels, torch.full_like(labels, -1))

    best_val, best_state, patience = -1.0, None, 0
    for epoch in range(1, epochs + 1):
        encoder.train()
        head.train()
        opt.zero_grad()
        h = encoder(x_in, adj) if use_adj else encoder(x_in)
        loss = focal(head(h), train_labels)
        loss.backward()
        torch.nn.utils.clip_grad_norm_(
            list(encoder.parameters()) + list(head.parameters()), 5.0)
        opt.step()
        sched.step()

        encoder.eval()
        head.eval()
        with torch.no_grad():
            h = encoder(x_in, adj) if use_adj else encoder(x_in)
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
    encoder.eval()
    head.eval()
    with torch.no_grad():
        h = encoder(x_in, adj) if use_adj else encoder(x_in)
        test_m = evaluate(head(h), labels, te)
    return test_m


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epochs", type=int, default=120)
    parser.add_argument("--seeds", type=int, nargs="+", default=[11, 22, 33])
    parser.add_argument("--methods", nargs="+",
                        default=["kmer_only", "fixed_gcn", "esm_mlp"])
    args = parser.parse_args()

    device = "cuda" if torch.cuda.is_available() else "cpu"
    esm, kmer, labels, adj = load_inputs(device)
    RESULTS.mkdir(parents=True, exist_ok=True)
    tr, va, te = split_labeled(labels)
    print(f"train {len(tr)} / val {len(va)} / test {len(te)}")

    rows, summary = [], {}
    for name in args.methods:
        seed_metrics = []
        for seed in args.seeds:
            m = run_one(name, seed, esm, kmer, labels, adj, args.epochs)
            seed_metrics.append(m)
            rows.append({"method": name, "seed": seed, **m})
            print(f"{name:12s} seed={seed:<3d} " +
                  " ".join(f"{k}={v:.4f}" for k, v in m.items()))
        agg = {}
        for key in seed_metrics[0]:
            vals = [mm[key] for mm in seed_metrics]
            agg[key] = [float(np.mean(vals)), float(np.std(vals))]
        summary[name] = agg

    with open(RESULTS / "baseline_runs.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    with open(RESULTS / "baseline_summary.json", "w") as fh:
        json.dump(summary, fh, indent=2)

    print("\n=== 汇总（mean ± std）===")
    for name, agg in summary.items():
        print(f"{name:12s} microF1 {agg['micro_f1'][0]:.4f} "
              f"macroF1 {agg['macro_f1'][0]:.4f} "
              f"microAUPRC {agg['micro_auprc'][0]:.4f} "
              f"macroAUPRC {agg['macro_auprc'][0]:.4f}")


if __name__ == "__main__":
    main()
