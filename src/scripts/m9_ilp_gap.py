"""M9: quantify how close the greedy facility-location coverage is to optimal.

Three reference points are reported for the node-coverage objective F(S):
  - LP relaxation upper bound (continuous, fast): an upper bound on the optimum;
  - exact ILP optimum for the small budgets k=5 and k=10 (HiGHS, bounded time);
  - the 1-1/e theoretical approximation guarantee.
None of these concerns predictive AP; the greedy AP is evaluated separately.
"""
import gzip
import csv
import json
import time
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.optimize import milp, LinearConstraint, Bounds

sys.path.insert(0, __file__.rsplit("\\", 1)[0] if "\\" in __file__ else
                __file__.rsplit("/", 1)[0])
from _paths import ROOT

N = 22319
K_LIST = [5, 10, 20, 40, 80, 150]
EXACT_K = [5]
OUT = ROOT / "data" / "05_results" / "wp23_selection" / "m9_ilp_gap.json"

# --- membership matrix A (308 x 22319) ---
gset = {}
with gzip.open(ROOT / "data" / "03_processed" / "anchor_308" /
               "anchor_mapping.csv.gz", "rt") as fh:
    for r in csv.DictReader(fh):
        gset.setdefault(r["genome"], set()).add(int(r["node"]))
genomes = sorted(gset)
assert len(genomes) == 308
gi = {g: i for i, g in enumerate(genomes)}
rows, cols = [], []
for g, ns in gset.items():
    for n in ns:
        rows.append(gi[g]); cols.append(n)
A = csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(308, N))

with open(ROOT / "data" / "05_results" / "wp23_selection" /
          "s5_selection.json") as fh:
    prior = json.load(fh)
greedy_cov = prior["greedy_node_coverage"]
assert len(greedy_cov) == 308

# --- node-coverage constraint y_n - sum_{g:n in g} x_g <= 0 ---
AT = A.T.tocsr()
r_idx, c_idx, vals = [], [], []
for n in range(N):
    gidx = AT[n].indices
    for g in gidx:
        r_idx.append(n); c_idx.append(g); vals.append(-1.0)
    r_idx.append(n); c_idx.append(308 + n); vals.append(1.0)
node_con = csr_matrix((vals, (r_idx, c_idx)), shape=(N, 308 + N))

bounds = Bounds(lb=0, ub=1)
c = np.concatenate([np.zeros(308), -np.ones(N)])
integrality = np.ones(308 + N)

if OUT.exists():
    with open(OUT) as fh:
        result = json.load(fh)
else:
    result = {"membership_genomes": 308, "nodes": N, "budgets": {}}
for k in K_LIST:
    if str(k) in result["budgets"]:
        print(f"k={k:3d} cached, skip", flush=True)
        continue
    budget_con = csr_matrix((np.ones(308),
                            (np.zeros(308), np.arange(308))),
                           shape=(1, 308 + N))
    constraints = [
        LinearConstraint(node_con, ub=np.zeros(N)),
        LinearConstraint(budget_con, lb=k, ub=k),
    ]
    # LP relaxation upper bound (no integrality)
    t0 = time.time()
    lp = milp(c=c, constraints=constraints, integrality=np.zeros(308 + N),
              bounds=bounds, options={"time_limit": 120})
    lp_bound = int(np.floor(-lp.fun + 1e-9))
    lp_dt = time.time() - t0

    entry = {
        "greedy_coverage": greedy_cov[k - 1],
        "lp_relaxation_upper_bound": lp_bound,
        "greedy_over_lp_bound": greedy_cov[k - 1] / lp_bound,
        "one_minus_1_over_e": 1 - 1 / np.e,
        "lp_solve_seconds": lp_dt,
    }

    if k in EXACT_K:
        t0 = time.time()
        res = milp(c=c, constraints=constraints, integrality=integrality,
                   bounds=bounds, options={"time_limit": 600,
                                          "mip_rel_gap": 0.002})
        dt = time.time() - t0
        opt_cov = int(round(-res.fun))
        entry.update({
            "ilp_optimal_coverage": opt_cov,
            "greedy_over_optimal": greedy_cov[k - 1] / opt_cov,
            "greedy_gap_nodes": opt_cov - greedy_cov[k - 1],
            "ilp_status": res.message,
            "ilp_solve_seconds": dt,
        })
    result["budgets"][str(k)] = entry
    print(f"k={k:3d} greedy={greedy_cov[k-1]:5d} LPbound={lp_bound:5d} "
          f"g/LP={greedy_cov[k-1]/lp_bound:.4f}" +
          (f" optimal={entry.get('ilp_optimal_coverage')} "
           f"g/opt={entry.get('greedy_over_optimal'):.4f}"
           if k in EXACT_K else "") + f" (LP {lp_dt:.1f}s)", flush=True)
    with open(OUT, "w") as fh:
        json.dump(result, fh, indent=2)

print("wrote", OUT)
