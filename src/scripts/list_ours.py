import pandas as pd

ROOT = "/mnt/g/DoubaoData/chats/2026-12-17/PanPath"
cv = pd.read_csv(f"{ROOT}/data/05_results/wp4_full/full_grouped_cv.csv")
ours = sorted(cv.antibiotic.unique())
print(f"OUR {len(ours)} antibiotics:")
for i, a in enumerate(ours):
    print(f"  {i+1:2d}. {a}")
