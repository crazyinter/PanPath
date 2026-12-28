"""路径 B 阶段 B：冻结节点表示 + 证据加权集合聚合 → 样本级 AMR/VF 多标签推理。

训练：301 非 holdout 基因组（真实节点 + anchor dropout 模拟 reads 不完整）。
测试：7 holdout（reads 实际锚定节点，含噪声/额外节点）。
标签：清洗后 33 获得性 AMR + 91 附属 VF，共 124 类。

配置：
  full_ev      full 节点表示 + 证据 PMA（完整）
  full_noev    full 节点表示 + 无证据 PMA
  full_mean    full 节点表示 + mean
  nograph_ev   no_graph 节点表示 + 证据 PMA
  esm_ev       esm_only 节点表示 + 证据 PMA

用法（WSL panpath-ml）：
  python src/scripts/train_pathB_sample.py --set_epochs 80
"""
from __future__ import annotations
# --- portable work root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable work root ---

import argparse
import csv
import json
import pickle
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

import numpy as np
import torch
from torch import nn
from sklearn.metrics import average_precision_score, f1_score

from panpath.wp2_annotation.multilabel import FocalLoss, MultiLabelHead
from panpath.wp2_annotation.evidence_set_encoder import (
    EvidenceSetEncoder, build_evidence_vector, collate_evidence_sets)

PROC = ROOT / "data/03_processed"
CLEAN = PROC / "clean_labels_308"
REPR_DIR = (_WORK / "panpath_anchor/node_repr")
CACHE = (_WORK / "panpath_anchor/pathB_cache")
RESULTS = ROOT / "data/05_results/wp3_pathB"
RESULTS.mkdir(parents=True, exist_ok=True)
HIDDEN = 256
HOLDOUTS = ["GCF_051521945.1", "GCF_055393375.1", "GCF_055661385.1",
            "GCF_059719305.1", "GCF_060345225.1", "GCF_988230075.1",
            "GCF_988243485.1"]

pyg = torch.load(PROC / "pangenome_pyg_308.pt", weights_only=False)
part_id = pyg["partition_id"].numpy()
genome_nodes = pickle.load(open(CACHE / "genome_nodes.pkl", "rb"))
allg = sorted(genome_nodes)
gidx = {g: i for i, g in enumerate(allg)}

anchor = pickle.load(open(CACHE / "holdout_anchor_evidence.pkl", "rb"))
node_freq = anchor["node_freq"]
holdout_reads = anchor["node_reads"]

# 合并标签（124 类）
amr_y = np.load(CLEAN / "acquired_amr_sample_labels.npy")
vf_y = np.load(CLEAN / "acquired_vf_sample_labels.npy")
Yall = np.hstack([amr_y, vf_y]).astype(np.float32)
n_amr, n_vf = amr_y.shape[1], vf_y.shape[1]
ncls = n_amr + n_vf
print(f"样本 {len(allg)}，标签 {ncls}（AMR {n_amr} + VF {n_vf}）")

def make_sample(genome, node_reads_map=None):
    """构造一个样本：成员节点 + 证据向量。"""
    if node_reads_map is not None:  # holdout：reads 锚定
        nodes = sorted(node_reads_map)
        reads_fn = lambda n: node_reads_map[n]
    else:  # 训练：真实节点
        nodes = sorted(genome_nodes[genome])
        reads_fn = lambda n: 1000.0  # 充分覆盖占位
    members, evidence = [], []
    for n in nodes:
        members.append(n)
        evidence.append(build_evidence_vector(
            n, reads_fn(n), int(part_id[n]), float(node_freq[n])))
    return {"members": members, "evidence": evidence,
            "label": Yall[gidx[genome]]}

train_genomes = [g for g in allg if g not in HOLDOUTS]
train_base = [make_sample(g) for g in train_genomes]
holdout_samples = [make_sample(g, holdout_reads[g]) for g in HOLDOUTS]
_ho_y = np.array([s["label"] for s in holdout_samples])
EVAL_CLASSES = np.where(_ho_y.sum(axis=0) > 0)[0]
print(f"holdout 可评估类 {len(EVAL_CLASSES)} / {ncls}")

def anchor_dropout(sample, rng):
    """随机保留成员，模拟 reads 不完整锚定。"""
    keep = rng.uniform(0.6, 1.0)
    k = max(1, int(len(sample["members"]) * keep))
    sel = sorted(rng.choice(len(sample["members"]), k, replace=False))
    return {"members": [sample["members"][i] for i in sel],
            "evidence": [sample["evidence"][i] for i in sel],
            "label": sample["label"]}

def evaluate(node_repr, set_enc, head, samples, device, eval_classes):
    set_enc.eval(); head.eval()
    probs, yt = [], []
    with torch.no_grad():
        for b in range(0, len(samples), 8):
            mb, pad, ev = collate_evidence_sets(samples[b:b + 8], device)
            out = set_enc(node_repr, mb, pad, ev)
            probs.append(torch.sigmoid(head(out)).cpu().numpy())
            yt.append(np.array([s["label"] for s in samples[b:b + 8]]))
    probs = np.vstack(probs)[:, eval_classes]
    yt = np.vstack(yt)[:, eval_classes]
    pred = (probs >= 0.5).astype(int)
    return probs, yt, {
        "micro_f1": f1_score(yt, pred, average="micro", zero_division=0),
        "macro_f1": f1_score(yt, pred, average="macro", zero_division=0),
        "mAP": average_precision_score(yt, probs, average="macro")}

CONFIG_VARIANT = {
    "full_ev": ("full", True, False), "full_noev": ("full", False, False),
    "full_mean": ("full", True, True), "nograph_ev": ("no_graph", True, False),
    "esm_ev": ("esm_only", True, False)}

def run_config(config, seed, epochs, device):
    variant, use_ev, mean_pool = CONFIG_VARIANT[config]
    node_repr = torch.load(REPR_DIR / f"{variant}_seed{seed}.pt").to(device)
    torch.manual_seed(seed); rng = np.random.default_rng(seed)
    set_enc = EvidenceSetEncoder(
        HIDDEN, use_evidence=use_ev, mean_pool=mean_pool).to(device)
    head = MultiLabelHead(HIDDEN, ncls).to(device)
    focal = FocalLoss(gamma=2.0)
    params = list(set_enc.parameters()) + list(head.parameters())
    opt = torch.optim.AdamW(params, lr=3e-4, weight_decay=1e-5)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(
        opt, T_max=epochs, eta_min=1e-6)
    for ep in range(epochs):
        set_enc.train(); head.train()
        order = rng.permutation(len(train_base))
        for b in range(0, len(train_base), 32):
            batch = [anchor_dropout(train_base[i], rng)
                     for i in order[b:b + 32]]
            mb, pad, ev = collate_evidence_sets(batch, device)
            opt.zero_grad()
            out = set_enc(node_repr, mb, pad, ev)
            y = torch.tensor(np.array([s["label"] for s in batch]),
                             device=device)
            focal(head(out), y).backward()
            nn.utils.clip_grad_norm_(params, 5.0)
            opt.step()
        sched.step()
    probs, yt, metrics = evaluate(node_repr, set_enc, head, holdout_samples,
                                  device, EVAL_CLASSES)
    # AMR / VF 分段指标（基于过滤后的列位置）
    amr_pos = [k for k, j in enumerate(EVAL_CLASSES) if j < n_amr]
    vf_pos = [k for k, j in enumerate(EVAL_CLASSES) if j >= n_amr]
    amr_m = (f1_score(yt[:, amr_pos], (probs[:, amr_pos] >= 0.5).astype(int),
                      average="micro", zero_division=0) if amr_pos else 0.0)
    vf_m = (f1_score(yt[:, vf_pos], (probs[:, vf_pos] >= 0.5).astype(int),
                     average="micro", zero_division=0) if vf_pos else 0.0)
    metrics["amr_micro_f1"] = amr_m; metrics["vf_micro_f1"] = vf_m
    return metrics

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--set_epochs", type=int, default=80)
    ap.add_argument("--seeds", type=int, nargs="+", default=[11, 22, 33])
    ap.add_argument("--configs", nargs="+", default=list(CONFIG_VARIANT))
    args = ap.parse_args()
    device = "cuda" if torch.cuda.is_available() else "cpu"

    rows, summary = [], {}
    for config in args.configs:
        seed_metrics = []
        for seed in args.seeds:
            m = run_config(config, seed, args.set_epochs, device)
            seed_metrics.append(m)
            rows.append({"config": config, "seed": seed, **m})
            print(f"{config:11s} seed={seed} "
                  f"microF1={m['micro_f1']:.4f} mAP={m['mAP']:.4f}",
                  flush=True)
        summary[config] = {k: [float(np.mean([mm[k] for mm in seed_metrics])),
                               float(np.std([mm[k] for mm in seed_metrics]))]
                           for k in seed_metrics[0]}

    with open(RESULTS / "pathB_runs.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    json.dump(summary, open(RESULTS / "pathB_summary.json", "w"), indent=2)
    print("\n=== 汇总（mean ± std）===")
    for c, agg in summary.items():
        print(f"{c:11s} microF1 {agg['micro_f1'][0]:.4f}±{agg['micro_f1'][1]:.4f} "
              f"macroF1 {agg['macro_f1'][0]:.4f} mAP {agg['mAP'][0]:.4f}")

if __name__ == "__main__":
    main()
