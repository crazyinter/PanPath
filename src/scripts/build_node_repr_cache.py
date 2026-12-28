"""路径 B 阶段 A：训练并缓存冻结节点表示（22319×256），多变体多种子。

变体：
  full      PanPathEncoder（稳健共现 R-PGAT + 超图）
  no_graph  GatedFusion + MLP（无 GNN）
  esm_only 仅 ESM 投影 + MLP（无图、无 kmer/struct）
节点级监督沿用旧 functional_labels（15 类），与 WP2 一致。
输出至 PANPATH_WORK 下 panpath_anchor/node_repr/<variant>_seed<seed>.pt。
"""
from __future__ import annotations
# --- portable work root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable work root ---

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

import numpy as np
import torch
from torch import nn

from panpath.features import GatedFusion
from panpath.wp2_annotation import build_relation_edge_index_robust
from panpath.wp2_annotation.model import PanPathEncoder
from panpath.wp2_annotation.multilabel import FocalLoss, MultiLabelHead

PROC = ROOT / "data/03_processed"
FEAT = PROC / "features_308"
OUT = (_WORK / "panpath_anchor/node_repr")
OUT.mkdir(parents=True, exist_ok=True)
HIDDEN = 256

class MLPFusionEncoder(nn.Module):
    def __init__(self, esm_dim, kmer_dim, struct_dim, hidden_dim, dropout=0.2):
        super().__init__()
        self.fusion = GatedFusion(esm_dim, kmer_dim, struct_dim, hidden_dim)
        self.blocks = nn.ModuleList([
            nn.Sequential(nn.Linear(hidden_dim, hidden_dim), nn.GELU(),
                          nn.Dropout(dropout)) for _ in range(2)])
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
                          nn.Dropout(dropout)) for _ in range(2)])
        self.norms = nn.ModuleList([nn.LayerNorm(hidden_dim) for _ in range(2)])

    def forward(self, esm, kmer=None, struct=None, edge_index=None,
                rel_type=None, edge_w=None, walks=None):
        h = self.proj(esm)
        for block, norm in zip(self.blocks, self.norms):
            h = norm(h + block(h))
        return h

def build_encoder(variant, esm_dim, kmer_dim, struct_dim):
    if variant == "full":
        return PanPathEncoder(esm_dim, kmer_dim, struct_dim, HIDDEN,
                              num_relations=2, gnn_layers=3, heads=4,
                              use_hypergraph=True), "robust"
    if variant == "no_graph":
        return MLPFusionEncoder(esm_dim, kmer_dim, struct_dim, HIDDEN), None
    if variant == "esm_only":
        return ESMOnlyEncoder(esm_dim, HIDDEN), None
    raise ValueError(variant)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--epochs", type=int, default=100)
    ap.add_argument("--seeds", type=int, nargs="+", default=[11, 22, 33])
    ap.add_argument("--variants", nargs="+",
                    default=["full", "no_graph", "esm_only"])
    args = ap.parse_args()
    device = "cuda" if torch.cuda.is_available() else "cpu"

    esm = torch.tensor(np.load(FEAT / "esm_features.npy")).to(device)
    kmer = torch.tensor(np.load(FEAT / "kmer_features.npy"))
    struct = torch.tensor(np.load(FEAT / "structural_features.npy"))
    kmer = ((kmer - kmer.mean(0)) / (kmer.std(0) + 1e-6)).to(device)
    struct = ((struct - struct.mean(0)) / (struct.std(0) + 1e-6)).to(device)
    node_labels = torch.tensor(np.load(FEAT / "functional_labels.npy"),
                               dtype=torch.long).to(device)

    data = torch.load(PROC / "pangenome_pyg_308.pt", weights_only=False)
    rb = build_relation_edge_index_robust(data.edge_index, data.pav, top_k=10)
    ei_r, rt_r, _, ew_r = rb
    rels = {"robust": (ei_r.to(device), rt_r.to(device), ew_r.to(device))}

    for variant in args.variants:
        for seed in args.seeds:
            target = OUT / f"{variant}_seed{seed}.pt"
            if target.exists():
                print(f"skip {target.name}")
                continue
            torch.manual_seed(seed); np.random.seed(seed)
            enc, rel_key = build_encoder(
                variant, esm.size(1), kmer.size(1), struct.size(1))
            enc = enc.to(device)
            head = MultiLabelHead(HIDDEN, node_labels.size(1)).to(device)
            focal = FocalLoss(gamma=2.0)
            params = list(enc.parameters()) + list(head.parameters())
            opt = torch.optim.AdamW(params, lr=1e-4, weight_decay=1e-5)
            sched = torch.optim.lr_scheduler.CosineAnnealingLR(
                opt, T_max=args.epochs)
            if rel_key is not None:
                ei, rt, ew = rels[rel_key]
            else:
                ei = rt = ew = None
            for ep in range(args.epochs):
                enc.train(); head.train(); opt.zero_grad()
                h = enc(esm, kmer, struct, ei, rt, ew, data.walks)
                loss = focal(head(h), node_labels)
                loss.backward()
                nn.utils.clip_grad_norm_(params, 5.0)
                opt.step(); sched.step()
            enc.eval()
            with torch.no_grad():
                repr_h = enc(esm, kmer, struct, ei, rt, ew, data.walks)
            torch.save(repr_h.detach().cpu(), target)
            print(f"saved {target.name} {tuple(repr_h.shape)}", flush=True)

if __name__ == "__main__":
    main()
