"""M1: separate coordinate information content from node count/coverage.

At fixed node budgets we choose coordinates with different rules and score them
with the identical frozen grouped-CV presence-only probe:
  - random: uniformly sampled nodes (three seeds);
  - high_prevalence / low_prevalence: nodes ranked by cohort frequency;
  - univariate: top-k nodes by |point-biserial correlation| with the label,
    computed inside each training fold (no test information);
  - known_amr: the 59 CARD-derived AMR nodes take priority, then univariate.
If information content rather than raw count drives prediction, univariate and
known_amr should reach high AP at small budgets where prevalence and random
selections of the same size do not.
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score
from joblib import Parallel, delayed

sys.path.insert(0, Path(__file__).resolve().parent)
from _paths import ROOT

N = 22319
BUDGETS = [50, 100, 200, 500, 1000]
RANDOM_SEEDS = [11, 22, 33]
EVID = ROOT / "data" / "04_external"
OOF = ROOT / "data" / "05_results" / "wp16_stats" / "frozen_oof"
OUT = ROOT / "data" / "05_results" / "wp21_mechanism"

# --- presence matrix ---
with open(EVID / "bvbrc" / "full_cohort.csv") as fh:
    all_gids = [r["genome_id"] for r in csv.DictReader(fh)]
gid_row = {g: i for i, g in enumerate(all_gids)}
X = np.zeros((len(all_gids), N), np.uint8)
for g in all_gids:
    e = np.load(EVID / f"full_evidence/{g}.npz")
    X[gid_row[g]] = (e["g_reads"] > 0).astype(np.uint8)
Xs = csr_matrix(X)
freq = np.asarray(Xs.mean(axis=0)).ravel()

# --- 59 known AMR nodes ---
amr_lab = np.load(ROOT / "data" / "03_processed" / "clean_labels_308" /
                  "acquired_amr_node_labels.npy")
amr_nodes = np.where(amr_lab.sum(axis=1) > 0)[0]
assert len(amr_nodes) == 59

# --- fixed masks independent of labels ---
high_idx = np.argsort(-freq, kind="stable")
low_idx = np.argsort(freq, kind="stable")
rng = np.random.default_rng(2026)
rand_idx = {s: rng.permutation(N) for s in RANDOM_SEEDS}


def pb_corr(Xtr, y):
    """|point-biserial correlation| for every binary column on training rows."""
    y = y.astype(float)
    n = len(y)
    p1 = y.mean()
    # per-column means and means within positive class
    col_sum = np.asarray(Xtr.sum(axis=0)).ravel().astype(float)
    Xc = Xtr.tocsc()
    pos_sum = np.asarray(Xtr[y == 1].sum(axis=0)).ravel().astype(float)
    n1 = y.sum()
    with np.errstate(divide="ignore", invalid="ignore"):
        m = col_sum / n
        m1 = pos_sum / n1
        m0 = (col_sum - pos_sum) / (n - n1)
        sd = np.sqrt(m * (1 - m))
        corr = np.abs((m1 - m0) / sd) * np.sqrt(p1 * (1 - p1))
    corr[~np.isfinite(corr)] = 0.0
    return corr


def select_mask(rule, k, Xtr, y):
    if rule == "high_prevalence":
        return high_idx[:k]
    if rule == "low_prevalence":
        return low_idx[:k]
    if rule.startswith("random_"):
        s = int(rule.split("_")[1])
        return rand_idx[s][:k]
    corr = pb_corr(Xtr, y)
    if rule == "univariate":
        return np.argsort(-corr, kind="stable")[:k]
    if rule == "known_amr":
        amr_priority = amr_nodes[np.argsort(-corr[amr_nodes], kind="stable")]
        if k <= len(amr_priority):
            return amr_priority[:k]
        rest = np.array([n for n in np.argsort(-corr, kind="stable")
                         if n not in set(amr_nodes)])[:k - len(amr_priority)]
        return np.concatenate([amr_priority, rest])
    raise ValueError(rule)


RULES = (["high_prevalence", "low_prevalence"]
         + [f"random_{s}" for s in RANDOM_SEEDS]
         + ["univariate", "known_amr"])


def run_task(fname):
    d = np.load(OOF / fname, allow_pickle=True)
    rows = np.array([gid_row[g] for g in d["gids"]])
    y, fold = d["y"].astype(int), d["fold"]
    Xsub = Xs[rows]
    out = {"antibiotic": str(d["antibiotic"]), "prevalence": float(y.mean())}
    for rule in RULES:
        per_budget = {}
        for k in BUDGETS:
            oof = np.zeros(len(y))
            for fk in sorted(np.unique(fold)):
                tr, te = fold != fk, fold == fk
                idx = select_mask(rule, k, Xsub[tr], y[tr])
                clf = LogisticRegression(max_iter=2000,
                                         class_weight="balanced", C=1.0)
                clf.fit(Xsub[tr][:, idx], y[tr])
                oof[te] = clf.predict_proba(
                    Xsub[te][:, idx])[:, 1]
            per_budget[str(k)] = float(average_precision_score(y, oof))
        out[rule] = per_budget
    return out


tasks = sorted(p.name for p in OOF.glob("*.npz"))
results = Parallel(n_jobs=8, verbose=5)(
    delayed(run_task)(f) for f in tasks)

# macro mean across tasks for every rule x budget
macro = {}
for rule in RULES:
    macro[rule] = {str(k): float(np.mean([r[rule][str(k)] for r in results]))
                   for k in BUDGETS}
out = {"n_tasks": len(results), "budgets": BUDGETS, "rules": RULES,
       "per_task": results, "macro_ap": macro}
with open(OUT / "m1_information_ranking.json", "w") as fh:
    json.dump(out, fh, indent=2)
print("macro AP by rule and budget:")
for rule in RULES:
    print(f"  {rule:16s} " + " ".join(
        f"k{k}:{macro[rule][str(k)]:.3f}" for k in BUDGETS))
print("wrote", OUT / "m1_information_ranking.json")
