# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import json

import numpy as np

ROOT = str(_ROOT)

with open(f"{ROOT}/data/05_results/wp10_extension/external_validation.json") as fh:
    disk = json.load(fh)
with open(f"{ROOT}/data/05_results/wp10_extension/mic_external_validation.json") as fh:
    mic = json.load(fh)


def summarize(records, name):
    print(f"\n=== {name} ===")
    for view in ["graph", "linear"]:
        sub = [r for r in records if r["view"] == view]
        auroc = np.mean([r["auroc"] for r in sub])
        auprc = np.mean([r["auprc"] for r in sub])
        bacc = np.mean([r["balanced_accuracy"] for r in sub])
        f1 = np.mean([r["f1"] for r in sub])
        print(f"{view:7s} n_abs={len(sub)} AUROC={auroc:.4f} AUPRC={auprc:.4f} "
              f"balAcc={bacc:.4f} F1={f1:.4f}")
    # wins
    wins = 0
    for ab in set(r["antibiotic"] for r in records):
        g = [r for r in records if r["antibiotic"] == ab and r["view"] == "graph"][0]
        l = [r for r in records if r["antibiotic"] == ab and r["view"] == "linear"][0]
        if g["auprc"] > l["auprc"]:
            wins += 1
    print(f"graph wins AUPRC: {wins}/{len(set(r['antibiotic'] for r in records))}")


summarize(disk, "DISK direct S/I/R (primary)")
summarize(mic, "MIC breakpoint converted (secondary)")
