"""Importable worker module for S1 uncertainty. The full presence matrix is sent
once through the initializer; each task receives only the boolean mask and the
small task arrays, avoiding repeated pickling of the large sparse matrix.
"""
import numpy as np
from sklearn.linear_model import LogisticRegression

_X = None


def init_worker(Xfull):
    global _X
    _X = Xfull


def fit_oof(mask, task):
    rr, y, folds = task
    Xsub = _X[:, mask]
    oofp = np.zeros(len(y))
    for k in sorted(np.unique(folds)):
        tr, te = folds != k, folds == k
        clf = LogisticRegression(max_iter=2000, class_weight="balanced", C=1.0)
        clf.fit(Xsub[rr][tr], y[tr])
        oofp[te] = clf.predict_proba(Xsub[rr][te])[:, 1]
    return oofp
