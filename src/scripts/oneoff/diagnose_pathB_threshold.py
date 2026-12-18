"""诊断路径 B 阈值：训练 full_ev 后逐类查看概率分布，测试多阈值与每类最优阈值上限。"""
from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import torch
from torch import nn
from sklearn.metrics import f1_score

PB_PATH = Path(__file__).resolve().parents[3] / "src/scripts/train_pathB_sample.py"
spec = importlib.util.spec_from_file_location("pb", PB_PATH)
pb = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pb)

device = "cuda" if torch.cuda.is_available() else "cpu"
seed, epochs = 11, 30
variant, use_ev, mean_pool = pb.CONFIG_VARIANT["full_ev"]
node_repr = torch.load(pb.REPR_DIR / f"{variant}_seed{seed}.pt").to(device)
torch.manual_seed(seed); rng = np.random.default_rng(seed)
from panpath.wp2_annotation.multilabel import FocalLoss, MultiLabelHead
set_enc = pb.EvidenceSetEncoder(256, use_evidence=True).to(device)
head = MultiLabelHead(256, pb.ncls).to(device)
focal = FocalLoss(2.0)
params = list(set_enc.parameters()) + list(head.parameters())
opt = torch.optim.AdamW(params, lr=3e-4, weight_decay=1e-5)
sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)
for ep in range(epochs):
    set_enc.train(); head.train()
    order = rng.permutation(len(pb.train_base))
    for b in range(0, len(pb.train_base), 32):
        batch = [pb.anchor_dropout(pb.train_base[i], rng)
                 for i in order[b:b + 32]]
        mb, pad, ev = pb.collate_evidence_sets(batch, device)
        opt.zero_grad()
        out = set_enc(node_repr, mb, pad, ev)
        y = torch.tensor(np.array([s["label"] for s in batch]), device=device)
        focal(head(out), y).backward()
        nn.utils.clip_grad_norm_(params, 5.0); opt.step()
    sched.step()

probs, yt, _ = pb.evaluate(node_repr, set_enc, head, pb.holdout_samples,
                           device, pb.EVAL_CLASSES)
print(f"概率整体 min={probs.min():.3f} max={probs.max():.3f} "
      f"mean={probs.mean():.3f}")
pos_mask = yt == 1
print(f"正样本位置 {int(pos_mask.sum())}，其概率："
      f"{np.round(probs[pos_mask],3)}")
neg = probs[~pos_mask]
print(f"负样本概率 p50={np.percentile(neg,50):.3f} "
      f"p90={np.percentile(neg,90):.3f} max={neg.max():.3f}")

print("\n全局阈值扫描 microF1：")
for t in [0.1, 0.2, 0.3, 0.4, 0.5, 0.6]:
    print(f"  t={t}: {f1_score(yt,(probs>=t).astype(int),average='micro',zero_division=0):.4f}")

# 每类独立最优阈值（oracle 上限）
best = []
for j in range(yt.shape[1]):
    cands = [0.1, 0.2, 0.3, 0.4, 0.5]
    scores = [f1_score(yt[:, j], (probs[:, j] >= t).astype(int),
                       zero_division=0) for t in cands]
    best.append(max(scores))
print(f"\n每类最优阈值 microF1（oracle）：{np.mean(best):.4f}（逐类平均）")
