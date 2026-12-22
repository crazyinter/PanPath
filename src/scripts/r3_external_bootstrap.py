import json
import re
from pathlib import Path

import numpy as np
from sklearn.metrics import average_precision_score

BASE = Path(r"G:\DoubaoData\chats\2026-12-17\PanPath")
SEED = 20261222
B = 5000
rng = np.random.default_rng(SEED)

# gid -> ST (actual number or '-' for untyped)
gid_st = {}
with open(BASE / r"data\05_results\wp14_st\liverpool_mlst_ecoli.tsv", encoding="utf-8") as fh:
    for line in fh:
        p = line.rstrip("\n").split("\t")
        gid = re.sub(r"\.fna$", "", Path(p[0]).name)
        gid_st[gid] = p[2].strip()

with open(BASE / r"data\05_results\wp10_extension\external_validation_probs.json", encoding="utf-8") as fh:
    raw = json.load(fh)

drugs = sorted({k.split("|")[0] for k in raw})
data = {}  # drug -> view -> arrays aligned to gids
for ab in drugs:
    g = raw[f"{ab}|graph"]
    l = raw[f"{ab}|linear"]
    assert g["gids"] == l["gids"]
    data[ab] = {
        "gids": g["gids"],
        "y": np.array(g["y"]),
        "graph": np.array(g["probs"]),
        "linear": np.array(l["probs"]),
    }

def ap(y, p):
    if np.unique(y).size < 2:
        return np.nan
    return average_precision_score(y, p)

# point estimates
point = {}
all_gids = set()
for ab in drugs:
    d = data[ab]
    ag, al = ap(d["y"], d["graph"]), ap(d["y"], d["linear"])
    point[ab] = {"n": len(d["y"]), "n_R": int(d["y"].sum()),
                 "graph_ap": ag, "linear_ap": al, "diff": ag - al,
                 "sens": float(d["graph"][d["y"] == 1].mean() if False else 0)}
    all_gids.update(d["gids"])

# group keys: known ST -> ST_x; untyped -> singleton
def group_of(gid):
    st = gid_st.get(gid, "-")
    return f"ST_{st}" if st not in ("-", "", "NA") else f"SINGLE_{gid}"

groups = {}
for gid in all_gids:
    groups.setdefault(group_of(gid), []).append(gid)
grp_names = list(groups.keys())
grp_idx = np.arange(len(grp_names))
print("n groups:", len(grp_names), "n gids:", len(all_gids))

def diffs_on_gidset(gid_order):
    out = {}
    for ab in drugs:
        d = data[ab]
        idx = {g: i for i, g in enumerate(d["gids"])}
        sel = [idx[g] for g in gid_order if g in idx]
        if not sel:
            out[ab] = np.nan
            continue
        sel = np.array(sel)
        y = d["y"][sel]
        ag, al = ap(y, d["graph"][sel]), ap(y, d["linear"][sel])
        out[ab] = ag - al
    return out

# group bootstrap
boot_macro_g, boot_macro_i = [], []
boot_drug = {ab: [] for ab in drugs}
for _ in range(B):
    picked = rng.choice(grp_idx, size=len(grp_idx), replace=True)
    gid_order = []
    for gi in picked:
        gid_order.extend(groups[grp_names[gi]])
    dd = diffs_on_gidset(gid_order)
    vals = np.array([dd[a] for a in drugs], dtype=float)
    boot_macro_g.append(np.nanmean(vals))
    for ab in drugs:
        boot_drug[ab].append(dd[ab])

# isolate bootstrap
gid_list = sorted(all_gids)
for _ in range(B):
    picked = rng.choice(gid_list, size=len(gid_list), replace=True)
    dd = diffs_on_gidset(list(picked))
    vals = np.array([dd[a] for a in drugs], dtype=float)
    boot_macro_i.append(np.nanmean(vals))

def pct(a):
    a = np.asarray(a, dtype=float)
    return [float(np.nanpercentile(a, 2.5)), float(np.nanpercentile(a, 97.5))]

result = {
    "seed": SEED, "n_boot": B, "n_groups": len(grp_names),
    "macro_diff_group_ci": pct(boot_macro_g),
    "macro_diff_isolate_ci": pct(boot_macro_i),
    "per_drug": {},
}
for ab in drugs:
    p = point[ab]
    result["per_drug"][ab] = {
        "n": p["n"], "n_R": p["n_R"],
        "graph_ap": p["graph_ap"], "linear_ap": p["linear_ap"],
        "diff": p["diff"], "diff_group_ci": pct(boot_drug[ab]),
    }

out = BASE / r"data\05_results\wp16_stats\r3_external_bootstrap.json"
with open(out, "w", encoding="utf-8") as fh:
    json.dump(result, fh, indent=2)

print("macro group CI:", result["macro_diff_group_ci"])
print("macro isolate CI:", result["macro_diff_isolate_ci"])
for ab in drugs:
    r = result["per_drug"][ab]
    print(f"{ab[:28]:30s} n={r['n']:4d} diff={r['diff']:+.3f} ci=({r['diff_group_ci'][0]:+.3f},{r['diff_group_ci'][1]:+.3f})")
