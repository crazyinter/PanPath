"""S6: Staphylococcus aureus cross-species validation.

Inductive, group-aware cross-validation on 400 S. aureus isolates across eight
antibiotics. Isolates sharing an MLST sequence type are kept in one fold so the
evaluation never tests on a lineage seen during training; isolates with an
unknown ST ('-') are treated as independent singleton groups. Three node sets
are compared: all 7,933 pangenome nodes, persistent+shell, and persistent only
(2,124 nodes). The same balanced logistic-regression learner is used throughout
so the comparison isolates the contribution of the accessory genome.
"""
import csv
import gzip
import json
from pathlib import Path

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score
import warnings
warnings.filterwarnings("ignore")

BASE = Path(r"G:\DoubaoData\chats\2026-12-17\PanPath")
SA = BASE / "data" / "08_saureus"
OUT = BASE / "data" / "05_results" / "wp24_saureus"
NNODE = 7933
DRUGS = ["penicillin", "methicillin", "ciprofloxacin", "erythromycin",
         "clindamycin", "gentamicin", "tetracycline",
         "trimethoprim/sulfamethoxazole"]
N_FOLD = 5
SEED = 20261223

# 1. evidence matrix
cohort = []
with open(SA / "sa_cohort.csv", newline="") as fh:
    for r in csv.DictReader(fh):
        cohort.append(r["genome_id"])
pos = {g: i for i, g in enumerate(cohort)}
X = np.zeros((len(cohort), NNODE), dtype=np.int32)
for g in cohort:
    X[pos[g]] = np.load(SA / "evidence" / f"{g}.npz")["g_reads"]
print("evidence matrix:", X.shape)

# 2. node partition from anchor mapping
node_part = {}
with gzip.open(SA / "anchor" / "anchor_mapping.csv.gz", "rt") as fh:
    for r in csv.DictReader(fh):
        node_part[int(r["node"])] = r["partition"]
parts = np.array([node_part[i] for i in range(NNODE)])
masks = {
    "all": np.ones(NNODE, bool),
    "persistent_shell": parts != "cloud",
    "persistent": parts == "persistent",
}
for name, m in masks.items():
    print(f"mask {name}: {m.sum()} nodes")

# 3. phenotype labels (R=1 positive)
pheno = {d: {} for d in DRUGS}
with open(SA / "sa_phenotype_matrix.csv", newline="") as fh:
    for r in csv.DictReader(fh):
        for d in DRUGS:
            v = r[d]
            if v != "":
                pheno[d][r["genome_id"]] = int(v)

# 4. MLST groups; unknown ST -> singleton
st_of = {}
with open(SA / "sa_mlst.tsv", newline="") as fh:
    for r in csv.reader(fh, delimiter="\t"):
        st_of[r[0].replace(".fasta", "")] = r[2]
groups = {}
for g in cohort:
    s = st_of.get(g, "-")
    key = f"singleton_{g}" if s == "-" else f"ST_{s}"
    groups.setdefault(key, []).append(g)
print("lineage groups:", len(groups))

# greedy balanced binning of groups into folds
rng = np.random.default_rng(SEED)
grp_items = sorted(groups.items(), key=lambda kv: -len(kv[1]))
fold_of = {}
fold_size = [0] * N_FOLD
for key, members in grp_items:
    f = int(np.argmin(fold_size))
    for g in members:
        fold_of[g] = f
    fold_size[f] += len(members)
folds = np.array([fold_of[g] for g in cohort])
print("fold sizes:", np.bincount(folds, minlength=N_FOLD))


def run_mask(mask):
    Xs = X[:, mask]
    per_drug = {}
    for d in DRUGS:
        labeled = [g for g in cohort if g in pheno[d]]
        idx = np.array([pos[g] for g in labeled])
        y = np.array([pheno[d][g] for g in labeled])
        oof = np.zeros(len(y))
        for f in range(N_FOLD):
            tr = folds[idx] != f
            te = folds[idx] == f
            if te.sum() == 0 or len(np.unique(y[tr])) < 2:
                continue
            clf = LogisticRegression(max_iter=2000, class_weight="balanced",
                                     C=1.0)
            clf.fit(Xs[idx][tr], y[tr])
            oof[te] = clf.predict_proba(Xs[idx][te])[:, 1]
        ap = average_precision_score(y, oof)
        per_drug[d] = {
            "n": int(len(y)), "n_resistant": int(y.sum()),
            "macro_ap": float(ap),
        }
    macro = float(np.mean([v["macro_ap"] for v in per_drug.values()]))
    return per_drug, macro


results = {}
for name, mask in masks.items():
    per_drug, macro = run_mask(mask)
    results[name] = {"per_drug": per_drug, "macro_ap": macro,
                     "n_nodes": int(mask.sum())}
    print(f"{name:18s} nodes={mask.sum():5d} macroAP={macro:.5f}")

# deltas against persistent baseline
base = results["persistent"]["macro_ap"]
for name in results:
    results[name]["delta_vs_persistent"] = results[name]["macro_ap"] - base

OUT.mkdir(parents=True, exist_ok=True)
json.dump({"results": results,
           "n_isolates": len(cohort),
           "n_lineage_groups": len(groups),
           "fold_sizes": [int(x) for x in np.bincount(folds, minlength=N_FOLD)],
           "drugs": DRUGS},
          open(OUT / "s6_saureus_cv.json", "w"), indent=2)
print("wrote", OUT / "s6_saureus_cv.json")
