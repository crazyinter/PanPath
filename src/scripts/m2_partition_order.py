"""M2: order-robust attribution of the reference gain to the persistent (P),
shell (S) and cloud (C) partitions.

For every task we evaluate all seven non-empty partition coalitions with the
frozen folds and a presence-only logistic probe. From those seven APs we (i)
reconstruct the incremental AP along all six possible ordering permutations,
and (ii) compute each partition's Shapley value. A column-permutation control
(within-partition columns independently permuted across isolates) destroys the
genotype-phenotype association while preserving partition size and marginal
column frequencies; its AP should collapse to the prevalence baseline.
"""
import gzip
import csv
import json
import sys
import math
import itertools
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score
from joblib import Parallel, delayed

sys.path.insert(0, Path(__file__).resolve().parent)
from _paths import ROOT

N = 22319
OUT = ROOT / "data" / "05_results" / "wp21_mechanism"
EVID = ROOT / "data" / "04_external"
OOF = ROOT / "data" / "05_results" / "wp16_stats" / "frozen_oof"

# --- node -> partition (verify each node has a single partition) ---
node_part = {}
with gzip.open(ROOT / "data" / "03_processed" / "anchor_308" /
               "anchor_mapping.csv.gz", "rt") as fh:
    for r in csv.DictReader(fh):
        n = int(r["node"])
        p = node_part.setdefault(n, r["partition"])
        assert p == r["partition"], (n, p, r["partition"])
parts = {p: np.array([n for n in range(N) if node_part[n] == p])
         for p in ("persistent", "shell", "cloud")}
print({p: len(v) for p, v in parts.items()}, flush=True)

# --- full presence matrix and gid -> row ---
with open(EVID / "bvbrc" / "full_cohort.csv") as fh:
    all_gids = [r["genome_id"] for r in csv.DictReader(fh)]
gid_row = {g: i for i, g in enumerate(all_gids)}
X = np.zeros((len(all_gids), N), np.uint8)
for g in all_gids:
    e = np.load(EVID / f"full_evidence/{g}.npz")
    X[gid_row[g]] = (e["g_reads"] > 0).astype(np.uint8)
Xs = csr_matrix(X)
print("presence matrix", Xs.shape, flush=True)

# --- seven coalitions; canonical key = letters in sorted order ---
P, S, C = parts["persistent"], parts["shell"], parts["cloud"]


def ckey(letters):
    return "".join(sorted(letters))


COAL = {
    ckey("P"): P, ckey("S"): S, ckey("C"): C,
    ckey("PS"): np.concatenate([P, S]),
    ckey("CP"): np.concatenate([C, P]),
    ckey("CS"): np.concatenate([C, S]),
    ckey("CPS"): np.arange(N),
}
MASKS = {name: np.zeros(N, bool) for name in COAL}
for name, idx in COAL.items():
    MASKS[name][idx] = True
PART_OF = {"P": "persistent", "S": "shell", "C": "cloud"}
PERMS = list(itertools.permutations("PSC"))


def cv_ap(Xsub, y, fold, mask):
    oof = np.zeros(len(y))
    for k in sorted(np.unique(fold)):
        tr, te = fold != k, fold == k
        clf = LogisticRegression(solver="liblinear", max_iter=1000,
                                 class_weight="balanced", C=1.0)
        clf.fit(Xsub[tr][:, mask], y[tr])
        oof[te] = clf.predict_proba(Xsub[te][:, mask])[:, 1]
    return float(average_precision_score(y, oof))


def permuted_ap(Xsub, y, fold, cols, seed):
    rng = np.random.default_rng(seed)
    Xp = Xsub[:, cols].toarray()
    for j in range(Xp.shape[1]):
        Xp[:, j] = rng.permutation(Xp[:, j])
    oof = np.zeros(len(y))
    for k in sorted(np.unique(fold)):
        tr, te = fold != k, fold == k
        clf = LogisticRegression(solver="liblinear", max_iter=1000,
                                 class_weight="balanced", C=1.0)
        clf.fit(csr_matrix(Xp[tr]), y[tr])
        oof[te] = clf.predict_proba(csr_matrix(Xp[te]))[:, 1]
    return float(average_precision_score(y, oof))


def run_task(fname):
    d = np.load(OOF / fname, allow_pickle=True)
    rows = np.array([gid_row[g] for g in d["gids"]])
    y, fold = d["y"].astype(int), d["fold"]
    Xsub = Xs[rows]
    prev = float(y.mean())
    ap = {name: cv_ap(Xsub, y, fold, m) for name, m in MASKS.items()}
    # six orderings of incremental AP; empty-set AP = prevalence baseline
    order_inc = {}
    for perm in PERMS:
        prev_ap, inc = prev, []
        for j in range(3):
            key = "".join(sorted(perm[:j + 1]))
            inc.append(ap[key] - prev_ap)
            prev_ap = ap[key]
        order_inc["".join(perm)] = inc
    # Shapley value of each partition
    shap = {}
    for tgt in "PSC":
        others = [z for z in "PSC" if z != tgt]
        vals = []
        for r in range(3):
            for coal in itertools.combinations(others, r):
                k0 = "".join(sorted(coal))
                k1 = "".join(sorted(coal + (tgt,)))
                w = (math.factorial(r) * math.factorial(2 - r)
                     / math.factorial(3))
                vals.append(w * (ap[k1] - (prev if not k0 else ap[k0])))
        shap[tgt] = float(sum(vals))
    # column-permutation control on each single partition
    ctrl = {p: permuted_ap(Xsub, y, fold, parts[PART_OF[p]],
                           hash((fname, p)) & 0xffffffff) for p in "PSC"}
    return {"antibiotic": str(d["antibiotic"]), "prevalence": prev,
            "coalition_ap": ap, "order_increments": order_inc,
            "shapley": shap, "permuted_control_ap": ctrl}


tasks = sorted(p.name for p in OOF.glob("*.npz"))
results = Parallel(n_jobs=6, verbose=5)(
    delayed(run_task)(f) for f in tasks)

# macro averages
macro = {name: float(np.mean([r["coalition_ap"][name] for r in results]))
         for name in COAL}
macro_shap = {p: float(np.mean([r["shapley"][p] for r in results]))
              for p in "PSC"}
macro_ctrl = {p: float(np.mean([r["permuted_control_ap"][p] for r in results]))
              for p in "PSC"}
# range of each partition's increment across the six orderings
order_ranges = {}
for pos in range(3):
    vals = [r["order_increments"]["".join(perm)][pos]
            for r in results for perm in PERMS]
# per-partition increment spread (its increment when added at each position)
spread = {p: [] for p in "PSC"}
for r in results:
    for perm in PERMS:
        for pos, tgt in enumerate(perm):
            spread[tgt].append(r["order_increments"]["".join(perm)][pos])
spread = {p: {"min": float(np.min(v)), "max": float(np.max(v)),
              "mean": float(np.mean(v))} for p, v in spread.items()}

out = {"n_tasks": len(results), "per_task": results,
       "macro_coalition_ap": macro, "macro_shapley": macro_shap,
       "macro_permuted_control_ap": macro_ctrl,
       "partition_increment_spread": spread}
with open(OUT / "m2_partition_order.json", "w") as fh:
    json.dump(out, fh, indent=2)
print("macro coalition:", {k: round(v, 4) for k, v in macro.items()})
print("macro shapley:", {k: round(v, 4) for k, v in macro_shap.items()})
print("macro control:", {k: round(v, 4) for k, v in macro_ctrl.items()})
print("wrote", OUT / "m2_partition_order.json")
