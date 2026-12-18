import json
from pathlib import Path
import numpy as np

FEAT = Path(__file__).resolve().parents[3] / "data/03_processed/features_308"
lab = np.load(FEAT / "functional_labels.npy")
names = json.load(open(FEAT / "functional_label_names.json"))
print("shape", lab.shape, "dtype", lab.dtype)
vals, cnt = np.unique(lab, return_counts=True)
print("unique values:", dict(zip(vals.tolist(), cnt.tolist())))
print("\nper-column positives (==1) / negatives (==-1):")
for j, nm in enumerate(names):
    col = lab[:, j]
    print(f"{j:2d} {nm:28s} pos={int((col==1).sum()):5d} neg={int((col==-1).sum()):5d}")
