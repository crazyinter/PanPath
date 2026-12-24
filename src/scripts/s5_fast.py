"""Fast S5 uncertainty: workers hold the full X once via an initializer; each task
sends only the small boolean mask and task arrays, eliminating the repeated
pickling of the large sparse matrix. Same subsets, checkpointing and summary as
the robust version, and it resumes from the same state file.
"""
import os
# Force single-threaded BLAS/OpenMP inside every worker: six worker processes
# each spawning 24+ BLAS threads oversubscribe the 32 logical cores and inflate
# CPU. Must be set before numpy/sklearn are imported.
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import gzip
import csv
import json
import sys
import warnings
from pathlib import Path

import numpy as np
from joblib import Parallel, delayed
from scipy.sparse import csr_matrix

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import s5_worker

warnings.filterwarnings("ignore")
os.environ.setdefault("PYTHONUNBUFFERED", "1")

ROOT = Path(os.environ.get("PANPATH_ROOT",
                           r"G:\DoubaoData\chats\2026-12-17\PanPath"))
OUT = ROOT / "data" / "05_results" / "wp23_selection"
STATE = OUT / "s5_random_uncertainty.json"
N = 22319
K_LIST = [10, 40, 150]
N_REPEAT = 20
N_JOBS = 6

# construction-genome -> node membership
gset = {}
with gzip.open(ROOT / "data" / "03_processed" / "anchor_308" /
               "anchor_mapping.csv.gz", "rt") as fh:
    for r in csv.DictReader(fh):
        gset.setdefault(r["genome"], set()).add(int(r["node"]))
genomes = sorted(gset)
gi = {g: i for i, g in enumerate(genomes)}
rows, cols = [], []
for g, ns in gset.items():
    for n in ns:
        rows.append(gi[g]); cols.append(n)
A = csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(308, N))

# full evaluation presence matrix
evd = sorted((ROOT / "data" / "04_external" / "full_evidence").glob("*.npz"))
gpos = {f.stem: i for i, f in enumerate(evd)}
trows, tcols = [], []
for i, f in enumerate(evd):
    idx = np.nonzero(np.load(f)["g_reads"] > 0)[0]
    tcols.append(idx); trows.append(np.full(idx.size, i))
X = csr_matrix((np.ones(sum(c.size for c in tcols)),
                (np.concatenate(trows), np.concatenate(tcols))),
               shape=(len(evd), N))
tasks = {}
for f in sorted((ROOT / "data" / "05_results" / "wp16_stats" /
                 "frozen_oof").glob("*.npz")):
    d = np.load(f, allow_pickle=True)
    tasks[str(d["antibiotic"])] = (
        np.array([gpos[g] for g in list(d["gids"])]),
        d["y"].astype(int), d["fold"].astype(int))

# worker globals live in the importable s5_worker module; the full X is sent
# once per worker through the initializer.


def subset_mask(perm, k):
    m = np.zeros(N, bool)
    m[np.asarray(A[perm[:k]].sum(axis=0)).ravel() > 0] = True
    return m


with open(OUT / "s5_selection.json") as fh:
    prior = json.load(fh)
greedy = {f"k{k}": prior["results"][f"greedy_k{k}"]["macro_ap"] for k in K_LIST}

state = {"units": {f"k{k}": {} for k in K_LIST}, "greedy": greedy, "summary": None}
if STATE.exists():
    saved = json.load(open(STATE))
    for kk, d in saved.get("units", {}).items():
        state["units"].setdefault(kk, {}).update(d)
    print("resumed: " + ", ".join(
        f"{kk}={len(v)}/{N_REPEAT}" for kk, v in state["units"].items()), flush=True)


def save_state():
    tmp = STATE.with_suffix(".tmp")
    with open(tmp, "w") as fh:
        json.dump(state, fh, indent=2)
    os.replace(tmp, STATE)
    json.load(open(STATE))


for k in K_LIST:
    rng = np.random.default_rng(1000 + k)
    perms = [rng.permutation(308) for _ in range(N_REPEAT)]
    for rep in range(N_REPEAT):
        key = str(rep)
        if key in state["units"][f"k{k}"]:
            continue
        mask = subset_mask(perms[rep], k)
        aps = Parallel(n_jobs=N_JOBS, initializer=s5_worker.init_worker,
                       initargs=(X,))(
            delayed(s5_worker.fit_mask)(mask, tk) for tk in tasks.values())
        macro = float(np.mean(aps))
        state["units"][f"k{k}"][key] = macro
        save_state()
        print(f"k={k} rep={rep:2d} macroAP={macro:.5f} "
              f"[saved {len(state['units'][f'k{k}'])}/{N_REPEAT}]", flush=True)

summary = {}
for k in K_LIST:
    kk = f"k{k}"
    random_ap = np.array([state["units"][kk][str(r)] for r in range(N_REPEAT)])
    g = greedy[kk]
    diff = g - random_ap
    summary[kk] = {
        "n_repeat": N_REPEAT,
        "greedy_macro_ap": float(g),
        "random_macro_ap": [float(x) for x in random_ap],
        "random_mean": float(random_ap.mean()),
        "random_sd": float(random_ap.std(ddof=1)),
        "random_p2.5": float(np.percentile(random_ap, 2.5)),
        "random_p97.5": float(np.percentile(random_ap, 97.5)),
        "greedy_minus_random_mean": float(diff.mean()),
        "greedy_minus_random_sd": float(diff.std(ddof=1)),
        "greedy_percentile_vs_random": float((random_ap < g).mean() * 100),
    }
    s = summary[kk]
    print(f"--- {kk}: greedy={s['greedy_macro_ap']:.5f} "
          f"random={s['random_mean']:.5f}+/-{s['random_sd']:.5f} "
          f"diff={s['greedy_minus_random_mean']:.5f} "
          f"pct={s['greedy_percentile_vs_random']:.0f}%", flush=True)

state["summary"] = summary
save_state()
print("wrote and validated s5_random_uncertainty.json", flush=True)
