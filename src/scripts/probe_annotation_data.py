import numpy as np
import json

D = "/mnt/g/DoubaoData/chats/2026-12-17/PanPath/data/03_processed/features_308"

esm = np.load(f"{D}/esm_features.npy")
kmer = np.load(f"{D}/kmer_features.npy")
struct = np.load(f"{D}/structural_features.npy")
labels = np.load(f"{D}/functional_labels.npy")
names = json.load(open(f"{D}/functional_label_names.json"))

print("esm", esm.shape, esm.dtype)
print("kmer", kmer.shape, kmer.dtype)
print("struct", struct.shape, struct.dtype)
print("labels", labels.shape, labels.dtype)
print("label positive counts:")
for i, n in enumerate(names):
    print(f"  {i:2d} {n:28s} {int(labels[:, i].sum())}")
print("nodes with >=1 label:", int((labels.sum(axis=1) > 0).sum()))
