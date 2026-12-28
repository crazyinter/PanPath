"""经典基线：RF、XGBoost、ESM-only MLP、逻辑回归（同一划分，便于对比）。

输入为拼接的节点特征，多标签用 OneVsRest 包装。输出与 PanPath 同口径的
micro/macro F1 与 mAP。用法（WSL panpath-ml）：
  python src/scripts/baselines_classical.py
"""
from __future__ import annotations

import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

import numpy as np
import torch
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, f1_score
from sklearn.multiclass import OneVsRestClassifier
from sklearn.neural_network import MLPClassifier
from sklearn.preprocessing import StandardScaler
from xgboost import XGBClassifier

from panpath.wp2_annotation.splits import stratified_split


def report(name, y_true, y_score) -> None:
    y_pred = (y_score >= 0.5).astype(int)
    print(
        f"{name:12s} micro-F1 {f1_score(y_true, y_pred, average='micro'):.4f}  "
        f"macro-F1 {f1_score(y_true, y_pred, average='macro'):.4f}  "
        f"mAP {average_precision_score(y_true, y_score, average='macro'):.4f}"
    )


def main() -> None:
    feat_dir = PROJECT_ROOT / "data/03_processed/features"
    esm = np.load(feat_dir / "esm_features.npy")
    kmer = np.load(feat_dir / "kmer_features.npy")
    struct = np.load(feat_dir / "structural_features.npy")
    X = np.concatenate([esm, kmer, struct], axis=1)

    labels = torch.tensor(
        np.load(feat_dir / "labels_product_multilabel.npy"), dtype=torch.long
    )
    split = stratified_split(labels)
    tr, va, te = split["train"], split["val"], split["test"]
    y_all = labels.numpy()
    y_tr, y_te = y_all[tr], y_all[te]

    scaler = StandardScaler().fit(X[tr])
    Xtr_s, Xte_s = scaler.transform(X[tr]), scaler.transform(X[te])

    models = {
        "LogReg": OneVsRestClassifier(
            LogisticRegression(max_iter=1000, C=1.0)
        ),
        "RF": OneVsRestClassifier(
            RandomForestClassifier(n_estimators=300, n_jobs=-1, random_state=42)
        ),
        "XGBoost": OneVsRestClassifier(
            XGBClassifier(
                n_estimators=300, max_depth=6, learning_rate=0.1,
                n_jobs=-1, eval_metric="logloss",
            )
        ),
        "MLP": MLPClassifier(
            hidden_layer_sizes=(256, 128), max_iter=300,
            early_stopping=True, random_state=42,
        ),
    }

    for name, model in models.items():
        Xuse_tr = Xtr_s if name in ("LogReg", "MLP") else X[tr]
        Xuse_te = Xte_s if name in ("LogReg", "MLP") else X[te]
        model.fit(Xuse_tr, y_tr)
        score = model.predict_proba(Xuse_te)
        report(name, y_te, score)

    # ESM-only 逻辑回归（隔离蛋白语言模型本身的判别力，无图）
    esm_scaler = StandardScaler().fit(esm[tr])
    esm_logreg = OneVsRestClassifier(LogisticRegression(max_iter=1000, C=1.0))
    esm_logreg.fit(esm_scaler.transform(esm[tr]), y_tr)
    report("ESM-only", y_te, esm_logreg.predict_proba(esm_scaler.transform(esm[te])))


if __name__ == "__main__":
    main()
