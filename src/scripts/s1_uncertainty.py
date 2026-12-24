"""S1 uncertainty: confidence intervals for the key scaling configurations.

For a representative set of coordinate masks the models are retrained to retain
out-of-fold probabilities, then a paired isolate-level bootstrap (1,000 draws)
gives percentile 95% intervals for the macro AP and for each task AP. Workers
hold the full presence matrix once via an initializer and run single-threaded
BLAS to avoid oversubscription.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import json
import sys
import warnings
from pathlib import Path

import numpy as np
from joblib import Parallel, delayed
from scipy.sparse import csr_matrix
from sklearn.metrics import average_precision_score

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import s1_worker

warnings.filterwarnings("ignore")
ROOT = Path(os.environ.get("PANPATH_ROOT",
                           r"G:\DoubaoData\chats\2026-12-17\PanPath"))
EV = ROOT / "data" / "04_external" / "full_evidence"
OOF = ROOT / "data" / "05_results" / "wp16_stats" / "frozen_oof"
OUT = ROOT / "data" / "05_results" / "wp19_scaling"
N = 22319
N_JOBS = 6
N_BOOT = 1000
BOOT_SEED = 20261223
KEY_MASKS = ["persistent", "persistent_shell", "all", "prev_30", "prev_40",
              "rand_s0_10"]

# presence matrix
files = sorted(EV.glob("*.npz"))
gpos = {f.stem: i for i, f in enumerate(files)}
rows, cols = [], []
for i, f in enumerate(files):
    idx = np.nonzero(np.load(f)["g_reads"] > 0)[0]
    cols.append(idx); rows.append(np.full(idx.size, i))
X = csr_matrix((np.ones(sum(c.size for c in cols)),
                (np.concatenate(rows), np.concatenate(cols))),
               shape=(len(files), N))

node_prev = np.load(ROOT / "data" / "03_processed" / "anchor_308" /
                    "node_prevalence.npz")
part, prev = node_prev["partition"], node_prev["prevalence"]

# named masks
order = np.argsort(-prev)
rng_m = np.random.default_rng(20261223)
perm_rand = rng_m.permutation(N)
named = {
    "persistent": part == 0,
    "persistent_shell": part <= 1,
    "all": np.ones(N, bool),
    "prev_30": np.isin(np.arange(N), order[:round(0.30 * N)]),
    "prev_40": np.isin(np.arange(N), order[:round(0.40 * N)]),
    "rand_s0_10": np.isin(np.arange(N), perm_rand[:round(0.10 * N)]),
}

# tasks
tasks = {}
for f in sorted(OOF.glob("*.npz")):
    d = np.load(f, allow_pickle=True)
    tasks[str(d["antibiotic"])] = (
        np.array([gpos[g] for g in list(d["gids"])]),
        d["y"].astype(int), d["fold"].astype(int))
ab_list = list(tasks.keys())


def atomic_dump(obj, path):
    tmp = path.with_suffix(".tmp")
    with open(tmp, "w") as fh:
        json.dump(obj, fh, indent=2)
    os.replace(tmp, path)
    json.load(open(path))


results = {}
for name in KEY_MASKS:
    mask = named[name]
    oofp_list = Parallel(n_jobs=N_JOBS, initializer=s1_worker.init_worker,
                         initargs=(X,))(
        delayed(s1_worker.fit_oof)(mask, tasks[ab]) for ab in ab_list)
    stored = {ab: (tasks[ab][1], oofp_list[i]) for i, ab in enumerate(ab_list)}

    per_task_ap = {ab: float(average_precision_score(stored[ab][0],
                                                     stored[ab][1]))
                   for ab in ab_list}
    macro_point = float(np.mean(list(per_task_ap.values())))

    # aligned bootstrap: a single RNG stream reproduces the original ordering
    rng = np.random.default_rng(BOOT_SEED)
    boot_macro = []
    task_boot = {ab: [] for ab in ab_list}
    for _ in range(N_BOOT):
        b_aps = []
        for ab in ab_list:
            y, p = stored[ab]
            ix = rng.integers(0, len(y), len(y))
            if len(np.unique(y[ix])) < 2:
                continue
            ap = average_precision_score(y[ix], p[ix])
            b_aps.append(ap)
            task_boot[ab].append(ap)
        boot_macro.append(float(np.mean(b_aps)))

    results[name] = {
        "n_nodes": int(mask.sum()),
        "macro_ap": macro_point,
        "macro_ci": [float(np.percentile(boot_macro, 2.5)),
                     float(np.percentile(boot_macro, 97.5))],
        "per_task_ap": per_task_ap,
        "per_task_ci": {
            ab: [float(np.percentile(task_boot[ab], 2.5)),
                 float(np.percentile(task_boot[ab], 97.5))]
            for ab in ab_list},
    }
    atomic_dump(results, OUT / "s1_uncertainty.json")
    print(f"{name:18s} nodes={mask.sum():6d} macroAP={macro_point:.5f} "
          f"CI=[{results[name]['macro_ci'][0]:.5f},"
          f"{results[name]['macro_ci'][1]:.5f}]", flush=True)

print("wrote and validated s1_uncertainty.json", flush=True)
