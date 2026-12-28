"""Importable worker module for S5. Keeping the initializer and the per-task
function in a regular importable module makes joblib pickle them by reference,
so both share this module's real global state (the full X is sent once).
"""
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score

_WX = None
_A = None
_TASKS = None
_K = None


def init_worker(Xfull):
    global _WX
    _WX = Xfull


def init_rep_worker(Xfull, A, tasks, k):
    """Initializer for flattened repeat-level parallelism."""
    global _WX, _A, _TASKS, _K
    _WX = Xfull
    _A = A
    _TASKS = tasks
    _K = k


def fit_mask(mask, t):
    rr, y, folds = t
    Xsub = _WX[:, mask]
    oof = np.zeros(len(y))
    for k in sorted(np.unique(folds)):
        tr, te = folds != k, folds == k
        clf = LogisticRegression(max_iter=2000, class_weight="balanced", C=1.0)
        clf.fit(Xsub[rr][tr], y[tr])
        oof[te] = clf.predict_proba(Xsub[rr][te])[:, 1]
    return average_precision_score(y, oof)


def run_rep(rep):
    """Run one full random-subset repeat: all tasks fit serially inside a
    single worker process. The per-repeat RNG is derived independently so the
    result is reproducible regardless of execution order. The column slice is
    built once and reused across tasks.
    """
    perm = np.random.default_rng(1040 + int(rep)).permutation(_A.shape[0])
    covered = np.asarray(_A[perm[:_K]].sum(axis=0)).ravel() > 0
    Xsub = _WX[:, covered]
    aps = []
    for rr, y, folds in _TASKS:
        oof = np.zeros(len(y))
        for k in sorted(np.unique(folds)):
            tr, te = folds != k, folds == k
            clf = LogisticRegression(max_iter=2000, class_weight="balanced",
                                     C=1.0)
            clf.fit(Xsub[rr][tr], y[tr])
            oof[te] = clf.predict_proba(Xsub[rr][te])[:, 1]
        aps.append(average_precision_score(y, oof))
    return int(rep), float(np.mean(aps))
