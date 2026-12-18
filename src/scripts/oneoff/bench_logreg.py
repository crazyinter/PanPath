#!/usr/bin/env python3
import time
import numpy as np
from sklearn.linear_model import LogisticRegression

# 单线程，避免与主进程的多线程竞争
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
rng = np.random.default_rng(0)
# 典型规模：~7000 样本、22319 特征，稀疏二值（约 1/4 节点出现）
n, p = 7000, 22319
X = (rng.random((n, p)) < 0.23).astype(float)
y = (rng.random(n) < 0.3).astype(int)
t0 = time.time()
LogisticRegression(max_iter=2000, class_weight="balanced").fit(X, y)
dt = time.time() - t0
print(f"single fit (1 thread): {dt:.1f}s")
print(f"330 fits estimated single-thread: {330*dt/60:.1f} min")
