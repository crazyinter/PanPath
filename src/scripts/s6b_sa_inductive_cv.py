"""S6b: fully inductive, per-fold reference construction for S. aureus.

For every fold, the pangenome (family clustering, persistent/shell/cloud
partition, representative sequences and read-anchoring index) is rebuilt from
the 320 training isolates only. The 80 test isolates are then mapped onto that
training-only coordinate space; genes private to the test set have no node and
so produce no feature. No test genome participates in any stage of reference
construction. This is the strict inductive counterpart to the fixed-pangenome
S6 analysis.

The same balanced logistic-regression learner and the same lineage-grouped fold
assignment as S6 are used, so differences between the two scripts isolate only
the effect of reference-level transduction. Three node sets are compared:
all nodes, persistent+shell and persistent only, each defined within that
fold's own partition. Global per-drug AP is computed by pooling each fold's
held-out predictions; fold-level AP and a paired bootstrap provide uncertainty.
"""
import csv
import gzip
import json
import os
from pathlib import Path

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score
import warnings
warnings.filterwarnings("ignore")

BASE = Path(os.environ.get("PANPATH_ROOT",
                          r"G:\DoubaoData\chats\2026-12-17\PanPath"))
SA = BASE / "data" / "08_saureus"
FOLD_ROOT = SA / "inductive_folds"
OUT = BASE / "data" / "05_results" / "wp24b_inductive"
SEED = 20261223
BOOT_N = 1000
DRUGS = ["penicillin", "methicillin", "ciprofloxacin", "erythromycin",
         "clindamycin", "gentamicin", "tetracycline",
         "trimethoprim/sulfamethoxazole"]
NODE_SETS = ["all", "persistent_shell", "persistent"]

# cohort order and phenotype labels
cohort = []
with open(SA / "sa_cohort.csv", newline="") as fh:
    for r in csv.DictReader(fh):
        cohort.append(r["genome_id"])
pos = {g: i for i, g in enumerate(cohort)}

pheno = {d: {} for d in DRUGS}
with open(SA / "sa_phenotype_matrix.csv", newline="") as fh:
    for r in csv.DictReader(fh):
        for d in DRUGS:
            if r[d] != "":
                pheno[d][r["genome_id"]] = int(r[d])

split = json.load(open(OUT / "fold_split.json"))
fold_of = {g: int(f) for g, f in split["fold_of"].items()}
folds = {int(f): gs for f, gs in split["folds"].items()}
n_fold = len(folds)


def load_fold(f):
    """Per-fold node partition, node-set masks and evidence matrix."""
    root = FOLD_ROOT / f"fold{f}"
    node_part = {}
    with gzip.open(root / "anchor" / "anchor_mapping.csv.gz", "rt") as fh:
        for r in csv.DictReader(fh):
            node_part[int(r["node"])] = r["partition"]
    nnode = len(node_part)
    parts = np.array([node_part[i] for i in range(nnode)])
    masks = {
        "all": np.ones(nnode, bool),
        "persistent_shell": parts != "cloud",
        "persistent": parts == "persistent",
    }
    X = np.zeros((len(cohort), nnode), dtype=np.int32)
    fs = sorted((root / "evidence").glob("*.npz"))
    for z in fs:
        X[pos[z.stem]] = np.load(z)["g_reads"]
    return masks, X


def new_clf():
    return LogisticRegression(max_iter=2000, class_weight="balanced", C=1.0)


# global OOF store: oof[node_set][drug][gid] = held-out probability
oof = {ns: {d: {} for d in DRUGS} for ns in NODE_SETS}
fold_records = {ns: [] for ns in NODE_SETS}

for f in range(n_fold):
    masks, X = load_fold(f)
    test_gids = folds[f]
    train_gids = [g for g in cohort if fold_of[g] != f]
    rec = {"n_nodes": int(X.shape[1]), "node_set_nodes":
           {ns: int(masks[ns].sum()) for ns in NODE_SETS}}
    for ns in NODE_SETS:
        Xs = X[:, masks[ns]]
        per_drug_fold = {}
        for d in DRUGS:
            tr_g = [g for g in train_gids if g in pheno[d]]
            te_g = [g for g in test_gids if g in pheno[d]]
            tr_idx = np.array([pos[g] for g in tr_g])
            te_idx = np.array([pos[g] for g in te_g])
            y_tr = np.array([pheno[d][g] for g in tr_g])
            y_te = np.array([pheno[d][g] for g in te_g])
            if len(np.unique(y_tr)) < 2 or len(te_g) == 0:
                continue
            clf = new_clf()
            clf.fit(Xs[tr_idx], y_tr)
            p = clf.predict_proba(Xs[te_idx])[:, 1]
            for g, pv in zip(te_g, p):
                oof[ns][d][g] = float(pv)
            if y_te.sum() > 0 and y_te.sum() < len(y_te):
                per_drug_fold[d] = float(average_precision_score(y_te, p))
        fold_macro = float(np.mean(list(per_drug_fold.values()))) if \
            per_drug_fold else None
        rec.setdefault("drug_ap", {})[ns] = per_drug_fold
        rec.setdefault("fold_macro", {})[ns] = fold_macro
    for ns in NODE_SETS:
        fold_records[ns].append(rec)
    print(f"fold {f} done ({X.shape[1]} nodes)", flush=True)

results = {}
for ns in NODE_SETS:
    per_drug = {}
    for d in DRUGS:
        gids = [g for g in cohort if g in oof[ns][d]]
        y = np.array([pheno[d][g] for g in gids])
        p = np.array([oof[ns][d][g] for g in gids])
        per_drug[d] = {
            "n": int(len(y)),
            "n_resistant": int(y.sum()),
            "macro_ap": float(average_precision_score(y, p)),
        }
    macro = float(np.mean([v["macro_ap"] for v in per_drug.values()]))
    fold_macro = [fold_records[ns][f]["fold_macro"][ns] for f in range(n_fold)]
    results[ns] = {
        "per_drug": per_drug,
        "macro_ap": macro,
        "fold_macro_ap": fold_macro,
        "n_nodes_per_fold": [int(fold_records[ns][f]["n_nodes"])
                             for f in range(n_fold)],
    }

base = results["persistent"]["macro_ap"]
for ns in NODE_SETS:
    results[ns]["delta_vs_persistent"] = results[ns]["macro_ap"] - base

# cloud contrast: all vs persistent+shell, fold-level and paired bootstrap
all_minus_ps_fold = [results["all"]["fold_macro_ap"][f] -
                     results["persistent_shell"]["fold_macro_ap"][f]
                     for f in range(n_fold)]
rng = np.random.default_rng(SEED)
boot_diff = []
for _ in range(BOOT_N):
    m = []
    for d in DRUGS:
        gids = [g for g in cohort if g in oof["all"][d]]
        idx = rng.integers(0, len(gids), len(gids))
        ya = np.array([pheno[d][g] for g in gids])[idx]
        pa = np.array([oof["all"][d][g] for g in gids])[idx]
        ps_ = np.array([oof["persistent_shell"][d][g] for g in gids])[idx]
        if ya.sum() > 0:
            m.append(average_precision_score(ya, pa) -
                     average_precision_score(ya, ps_))
    boot_diff.append(np.mean(m))
cloud_contrast = {
    "all_minus_ps_per_fold": [float(x) for x in all_minus_ps_fold],
    "fold_mean": float(np.mean(all_minus_ps_fold)),
    "fold_sd": float(np.std(all_minus_ps_fold, ddof=1)),
    "fold_range": [float(np.min(all_minus_ps_fold)),
                   float(np.max(all_minus_ps_fold))],
    "paired_bootstrap_95ci": [float(np.percentile(boot_diff, 2.5)),
                              float(np.percentile(boot_diff, 97.5))],
    "n_bootstrap": BOOT_N,
}

payload = {
    "protocol": "per-fold fully inductive; reference rebuilt from training "
                "isolates only within each fold",
    "n_isolates": len(cohort),
    "n_lineage_groups": int(split["n_lineage_groups"]),
    "fold_sizes": [int(x) for x in split["fold_sizes"]],
    "seed": SEED,
    "drugs": DRUGS,
    "results": results,
    "cloud_contrast": cloud_contrast,
}
OUT.mkdir(parents=True, exist_ok=True)
with open(OUT / "s6b_sa_inductive_cv.json", "w") as fh:
    json.dump(payload, fh, indent=2)
json.load(open(OUT / "s6b_sa_inductive_cv.json"))
print("macro AP:", {ns: round(results[ns]["macro_ap"], 5) for ns in NODE_SETS})
print("cloud contrast:", json.dumps(cloud_contrast, indent=2))
print("wrote and validated s6b_sa_inductive_cv.json", flush=True)
