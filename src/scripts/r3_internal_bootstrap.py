import csv
import json
from pathlib import Path

import numpy as np
from sklearn.metrics import average_precision_score

BASE = Path(r"G:\DoubaoData\chats\2026-12-17\PanPath")
SEED = 20261222
B = 2000
rng = np.random.default_rng(SEED)

# ---- load 33 frozen OOF ----
oof_dir = BASE / r"data\05_results\wp16_stats\frozen_oof"
tasks = {}
all_gids = set()
for f in sorted(oof_dir.glob("*.npz")):
    d = np.load(f)
    ab = str(d["antibiotic"])
    tasks[ab] = {"gids": list(d["gids"]), "y": d["y"].astype(int),
                 "graph": d["graph"].astype(float), "linear": d["linear"].astype(float)}
    all_gids.update(d["gids"].tolist())
all_gids = sorted(all_gids)
print("total eval gids:", len(all_gids), "tasks:", len(tasks))

# ---- ST map ----
st_map = {}
with open(BASE / r"data\04_external\bvbrc\full_mlst.csv", encoding="utf-8") as fh:
    for r in csv.DictReader(fh):
        st_map[r["genome_id"]] = r["st"].strip()

# ---- accession -> biosample ----
acc_bs = {}
with open(BASE / r"data\04_external\bvbrc\ecoli_genome_accessions.jsonl", encoding="utf-8") as fh:
    for line in fh:
        r = json.loads(line)
        acc_bs[r["genome_id"]] = (r.get("biosample_accession") or "").strip()

# ---- construction-side biosample set (307) ----
with open(BASE / r"data\05_results\wp16_stats\gcf_biosample_cache.json", encoding="utf-8") as fh:
    con_bs = set(json.load(fh).values())
print("construction unique biosamples:", len(con_bs))

# ---- classify 9412 ----
g_bs, g_bsempty, g_missing = [], [], []
for g in all_gids:
    if g not in acc_bs:
        g_missing.append(g)
    elif acc_bs[g]:
        g_bs.append(g)
    else:
        g_bsempty.append(g)
print("has biosample:", len(g_bs), "empty biosample:", len(g_bsempty), "missing gid:", len(g_missing))
overlap = {acc_bs[g] for g in g_bs} & con_bs
print("biosample overlap with construction:", len(overlap))

unknown_st = [g for g in all_gids if st_map.get(g, "NA") in ("NA", "", "-")]
known_st_gids = [g for g in all_gids if g not in set(unknown_st)]
print("unknown ST:", len(unknown_st), "known ST gids:", len(known_st_gids))

def ap(y, p):
    if np.unique(y).size < 2:
        return np.nan
    return average_precision_score(y, p)

def task_diff(ab, gid_subset):
    t = tasks[ab]
    pos = {g: i for i, g in enumerate(t["gids"])}
    sel = [pos[g] for g in gid_subset if g in pos]
    if not sel:
        return np.nan
    sel = np.array(sel)
    return ap(t["y"][sel], t["graph"][sel]) - ap(t["y"][sel], t["linear"][sel])

def macro(tnames, gid_subset):
    vals = [task_diff(a, gid_subset) for a in tnames]
    return float(np.nanmean(vals))

def groups_for(gid_subset):
    grp = {}
    for g in gid_subset:
        key = f"ST_{st_map[g]}" if st_map.get(g, "NA") not in ("NA", "", "-") else f"SINGLE_{g}"
        grp.setdefault(key, []).append(g)
    return grp

def group_boot(tnames, gid_subset):
    grp = groups_for(gid_subset)
    names = list(grp.keys())
    gi = np.arange(len(names))
    boots = []
    for _ in range(B):
        picked = rng.choice(gi, size=len(gi), replace=True)
        gs = []
        for x in picked:
            gs.extend(names[x] and grp[names[x]])
        boots.append(macro(tnames, gs))
    return len(names), [float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))]

all_tasks = list(tasks.keys())
t32 = [a for a in all_tasks if a != "cephalothin"]
bs_set = set(g_bs)

# point estimates + CIs
rows = {}
rows["full_33"] = {"n_task": 33, "point": macro(all_tasks, all_gids)}
rows["full_33"]["n_group"], rows["full_33"]["ci"] = group_boot(all_tasks, all_gids)

rows["full_32"] = {"n_task": 32, "point": macro(t32, all_gids)}
rows["full_32"]["n_group"], rows["full_32"]["ci"] = group_boot(t32, all_gids)

# biosample subset pair count
n_pairs = sum(min(len([g for g in g_bs if g in tasks[a]["gids"]]), 0) or
              len(set(tasks[a]["gids"]) & bs_set) for a in t32)
rows["bs_32"] = {"n_task": 32, "point": macro(t32, g_bs)}
rows["bs_32"]["n_group"], rows["bs_32"]["ci"] = group_boot(t32, g_bs)
rows["bs_32"]["n_pairs"] = int(n_pairs)

rows["knownst_33"] = {"n_task": 33, "point": macro(all_tasks, known_st_gids)}

out = BASE / r"data\05_results\wp16_stats\r3_internal_strata.json"
with open(out, "w", encoding="utf-8") as fh:
    json.dump(rows, fh, indent=2)

for k, v in rows.items():
    print(k, "point=", round(v["point"], 4),
          "groups=", v.get("n_group"), "ci=", v.get("ci"), "pairs=", v.get("n_pairs"))
