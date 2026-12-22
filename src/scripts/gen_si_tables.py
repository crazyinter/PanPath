import json
from pathlib import Path

BASE = Path(r"G:\DoubaoData\chats\2026-12-17\PanPath")
out_lines = []

# ---- S1 rebuilt from frozen ----
s1 = json.load(open(BASE / r"data\05_results\wp16_stats\r3_frozen_s1.json", encoding="utf-8"))
rows = s1["rows"]
order = sorted(rows, key=lambda x: -rows[x]["n"])
out_lines.append("###S1TABLE###")
for ab in order:
    v = rows[ab]
    out_lines.append(f"| {ab} | {v['n']} | {v['n_R']} | {v['graph']:.3f} | {v['linear']:.3f} |")

# ---- S21b per-task graph gain (AP) ----
gg = json.load(open(BASE / r"data\05_results\wp10_extension\graph_gain_decomposition.json", encoding="utf-8"))
pa = gg["per_antibiotic"]
out_lines.append("###S21b###")
for ab in sorted(pa["graph_direct_LR"]):
    direct = pa["graph_direct_LR"][ab]["auprc"]
    d1 = pa["graph_hop1_LR"][ab]["auprc"] - direct
    d2 = pa["graph_hop2_LR"][ab]["auprc"] - direct
    out_lines.append(f"| {ab} | {direct:.4f} | {d1:+.5f} | {d2:+.5f} |")

# ---- S18 paired external ----
eb = json.load(open(BASE / r"data\05_results\wp16_stats\r3_external_bootstrap.json", encoding="utf-8"))
out_lines.append("###S18PAIRED###")
namemap = {"amoxicillin/clavulanic acid":"AMC","ampicillin":"AMP","cefoxitin":"FOX",
           "ciprofloxacin":"CIP","ertapenem":"ETP","gentamicin":"GEN",
           "meropenem":"MEM","piperacillin/tazobactam":"TZP"}
for ab, pd_ in eb["per_drug"].items():
    ci = pd_["diff_group_ci"]
    out_lines.append(f"| {namemap[ab]} | {pd_['n']} | {pd_['diff']:+.3f} | [{ci[0]:+.3f}, {ci[1]:+.3f}] |")

Path(BASE / "si_tables_dump.txt").write_text("\n".join(out_lines), encoding="utf-8")
print("written", len(out_lines), "lines")
