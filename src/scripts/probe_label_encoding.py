import numpy as np

D = "/mnt/g/DoubaoData/chats/2026-12-17/PanPath/data/03_processed/features_308"
labels = np.load(f"{D}/functional_labels.npy")
u, c = np.unique(labels, return_counts=True)
print("unique values:", dict(zip(u.tolist(), c.tolist())))
for v in u:
    print(f"value {v}: {int(c[list(u).index(v)])} cells")
# per-label count of +1 and -1
print("\nper-label (+1 positive / -1 negative / 0 unknown):")
for j in range(labels.shape[1]):
    col = labels[:, j]
    print(f"  {j:2d}: +1={int((col==1).sum())}  -1={int((col==-1).sum())}  0={int((col==0).sum())}")
