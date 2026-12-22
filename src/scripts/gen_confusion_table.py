import json
import os

base = r"G:\DoubaoData\chats\2026-12-17\PanPath"
with open(os.path.join(base, "data", "05_results", "wp16_stats",
                       "fixed_threshold_confusion.json")) as f:
    cm = json.load(f)

print("n keys:", len(cm))
rows = []
for name, d in cm.items():
    rows.append((name, d))
rows.sort(key=lambda r: r[1]["balanced_accuracy"])

lines = []
lines.append("| Antibiotic | n | R | TP | FP | TN | FN | Sensitivity | Specificity | Balanced accuracy |")
lines.append("|---|---|---|---|---|---|---|---|---|---|")
for name, d in rows:
    lines.append("| {a} | {n} | {r} | {TP} | {FP} | {TN} | {FN} | {se:.3f} | {sp:.3f} | {ba:.3f} |".format(
        a=name, n=d["n"], r=d["n_R"], TP=d["TP"], FP=d["FP"], TN=d["TN"], FN=d["FN"],
        se=d["sensitivity"], sp=d["specificity"], ba=d["balanced_accuracy"]))

out = os.path.join(base, "confusion_table_dump.txt")
with open(out, "w", encoding="utf-8") as f:
    f.write("\n".join(lines))
print("saved", out)
