#!/usr/bin/env python3
"""诊断纯培养AMR节点的BASM概率与归属，定位过度过滤。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

from pathlib import Path
import numpy as np

P = _ROOT
W6 = P / "data/05_results/wp6_mock"
bidx = np.load(W6 / "background_node_index.npz")
specific = bidx["bg_species"] == 0
bg_ident = bidx["bg_ident"]
probs = np.load(W6 / "basm_probabilities.npz")
amr = np.load(P / "data/03_processed/clean_labels_308/acquired_amr_node_labels.npy")
pure = np.load(P / "data/04_external/mock_evidence/ecoli_1.npz")
amr_any = (amr > 0).any(axis=1)
amr_hit = np.where((pure["g_reads"] > 0) & amr_any)[0]

print(f"纯培养命中的 {len(amr_hit)} 个AMR节点：")
for i in amr_hit:
    print(f"node {i:>5} {'特异性' if specific[i] else '共享':>4} "
          f"bg_species={bidx['bg_species'][i]:>2} bg_ident={bg_ident[i]:.3f} "
          f"sample_ident={pure['g_ident'][i]:.3f} q(ecoli_1)={probs['ecoli_1'][i]:.3f}")
