#!/usr/bin/env python3
"""WP10 #6: Focal vs plain BCE ablation on the WP2 annotation task.

Same full PanPathEncoder, same fixed split and hyperparameters; only the
loss changes. Ignores unlabeled (-1) positions. Three seeds.
"""
import csv
import json
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

import numpy as np
import torch
from torch import nn
from torch.nn import functional as F

from panpath.wp2_annotation.model import PanPathEncoder
from panpath.wp2_annotation.multilabel import FocalLoss, MultiLabelHead
from train_wp2_308 import (HIDDEN, RESULTS, build_model, evaluate, load_inputs,
                            split_labeled)

OUT = PROJECT_ROOT / "data/05_results/wp10_extension"
EPOCHS = 120
SEEDS = [11, 22, 33]


class PlainBCELoss(nn.Module):
    def forward(self, logits, targets):
        valid = targets >= 0
        bce = F.binary_cross_entropy_with_logits(
            logits, targets.clamp(min=0).float(), reduction="none")
        return (bce * valid).sum() / valid.sum()


def run(seed, loss_name, esm, kmer, struct, labels, relations, walks):
    torch.manual_seed(seed)
    np.random.seed(seed)
    edge_index, rel_type, edge_w, _ = relations["both"]
    edge_index = edge_index.to(esm.device)
    rel_type = rel_type.to(esm.device)
    edge_w = edge_w.to(esm.device)
    encoder = build_model("full", esm.size(1), kmer.size(1), struct.size(1),
                          relations).to(esm.device)
    head = MultiLabelHead(HIDDEN, labels.size(1), dropout=0.2).to(esm.device)
    criterion = FocalLoss(gamma=2.0) if loss_name == "focal" else PlainBCELoss()
    opt = torch.optim.AdamW(
        list(encoder.parameters()) + list(head.parameters()),
        lr=1e-4, weight_decay=1e-5)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=EPOCHS)

    tr, va, te = split_labeled(labels)
    train_mask = torch.full((labels.size(0),), -1, dtype=torch.long,
                            device=labels.device)
    train_mask[tr] = 0
    cond = (train_mask == 0).unsqueeze(1)
    train_labels = torch.where(cond, labels, torch.full_like(labels, -1))

    best_val, best_state, patience = -1.0, None, 0
    for _ in range(EPOCHS):
        encoder.train(); head.train()
        opt.zero_grad()
        h = encoder(esm, kmer, struct, edge_index, rel_type, edge_w, walks)
        loss = criterion(head(h), train_labels)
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
        return evaluate(head(h), labels, te)


def main():
    device = "cuda" if torch.cuda.is_available() else "cpu"
    esm, kmer, struct, labels, relations, walks = load_inputs(device)
    rows, summary = [], {}
    for loss_name in ("focal", "plain_bce"):
        seed_metrics = []
        for seed in SEEDS:
            m = run(seed, loss_name, esm, kmer, struct, labels, relations, walks)
            seed_metrics.append(m)
            rows.append({"loss": loss_name, "seed": seed, **m})
            print(f"{loss_name:10s} seed={seed:<3d} " +
                  " ".join(f"{k}={v:.4f}" for k, v in m.items()), flush=True)
        summary[loss_name] = {
            key: [float(np.mean([mm[key] for mm in seed_metrics])),
                  float(np.std([mm[key] for mm in seed_metrics]))]
            for key in seed_metrics[0]}

    with open(OUT / "focal_ablation.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    json.dump(summary, open(OUT / "focal_ablation.json", "w"), indent=2)
    print("\n", json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
