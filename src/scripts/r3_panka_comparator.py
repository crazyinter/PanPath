import json
from pathlib import Path

import numpy as np
from sklearn.feature_selection import SelectKBest, chi2
from sklearn.metrics import average_precision_score
from lightgbm import LGBMClassifier

BASE = Path(r"G:\DoubaoData\chats\2026-12-17\PanPath")
EV = BASE / r"data\04_external\full_evidence"
OOF = BASE / r"data\05_results\wp16_stats\frozen_oof"
KEEP_K = 2000
rng = 20261222

# ---- global presence matrices ----
ev_files = sorted(EV.glob("*.npz"))
gid_order = [f.stem for f in ev_files]
gid_pos = {g: i for i, g in enumerate(gid_order)}
N = len(gid_order)
Xg = np.zeros((N, 22319), dtype=np.uint8)
Xl = np.zeros((N, 22319), dtype=np.uint8)
for i, f in enumerate(ev_files):
    d = np.load(f)
    Xg[i] = (d["g_reads"] > 0)
    Xl[i] = (d["l_reads"] > 0)
print("presence loaded", Xg.shape, flush=True)

def lgb_oof(X, rows, y, folds):
    oof = np.zeros(len(y))
    for k in sorted(np.unique(folds)):
        tr, te = folds != k, folds == k
        if np.unique(y[tr]).size < 2:
            continue
        sel = SelectKBest(chi2, k=min(KEEP_K, X.shape[1]))
        Xtr = sel.fit_transform(X[rows][tr], y[tr])
        Xte = sel.transform(X[rows][te])
        spw = (tr.sum() - y[tr].sum()) / max(y[tr].sum(), 1)
        clf = LGBMClassifier(n_estimators=300, learning_rate=0.05, num_leaves=31,
                             scale_pos_weight=spw, random_state=rng, verbose=-1)
        clf.fit(Xtr, y[tr])
        oof[te] = clf.predict_proba(Xte)[:, 1]
    return oof

def ap(y, p):
    return average_precision_score(y, p) if np.unique(y).size >= 2 else np.nan

results = {}
for f in sorted(OOF.glob("*.npz")):
    d = np.load(f)
    ab = str(d["antibiotic"])
    gids = list(d["gids"]); y = d["y"].astype(int); folds = d["fold"].astype(int)
    rows = np.array([gid_pos[g] for g in gids])
    # LR frozen probabilities
    lr_g, lr_l = d["graph"].astype(float), d["linear"].astype(float)
    # LightGBM under identical protocol
    lg_g = lgb_oof(Xg, rows, y, folds)
    lg_l = lgb_oof(Xl, rows, y, folds)
    results[ab] = {
        "n": len(y), "n_R": int(y.sum()),
        "lr_graph_ap": ap(y, lr_g), "lgb_graph_ap": ap(y, lg_g),
        "lr_linear_ap": ap(y, lr_l), "lgb_linear_ap": ap(y, lg_l),
    }
    print(f"done {ab}", flush=True)

# macro averages
def macro(k):
    return float(np.mean([v[k] for v in results.values()]))
summary = {k: macro(k) for k in
           ["lr_graph_ap", "lgb_graph_ap", "lr_linear_ap", "lgb_linear_ap"]}
out = {"per_task": results, "macro": summary}
with open(BASE / r"data\05_results\wp16_stats\r3_panka_comparator.json", "w", encoding="utf-8") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps(summary, indent=2))
