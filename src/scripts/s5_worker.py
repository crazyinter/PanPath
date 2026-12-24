"""Importable worker module for S5. Keeping the initializer and the per-task
function in a regular importable module makes joblib pickle them by reference,
so both share this module's real global state (the full X is sent once).
"""
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score

_WX = None


def init_worker(Xfull):
    global _WX
    _WX = Xfull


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
