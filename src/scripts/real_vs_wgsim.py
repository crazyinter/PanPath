#!/usr/bin/env python3
"""WP15 真实 Illumina reads vs wgsim 模拟 reads 锚定并排对比。

对同时具备真实 evidence 与 contig(wgsim) evidence 的 isolate，
比较图/线性节点覆盖、reads 命中、平均一致性与节点集合重合。
"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import csv
import json
from pathlib import Path

import numpy as np

BASE = _ROOT
REAL = BASE / "data/06_external/liverpool/real_evidence"
WGSM = BASE / "data/06_external/liverpool/evidence"
OUT = BASE / "data/05_results/wp15_real_reads"
OUT.mkdir(parents=True, exist_ok=True)


def nodeset(arr):
    return set(np.where(arr > 0)[0].tolist())


rows = []
for rf in sorted(REAL.glob("*.npz")):
    wf = WGSM / rf.name
    if not wf.exists():
        continue
    r = np.load(rf)
    w = np.load(wf)
    r_g, w_g = nodeset(r["g_reads"]), nodeset(w["g_reads"])
    r_l, w_l = nodeset(r["l_reads"]), nodeset(w["l_reads"])
    inter_g, union_g = len(r_g & w_g), len(r_g | w_g)
    inter_l, union_l = len(r_l & w_l), len(r_l | w_l)
    rows.append({
        "isolate": rf.stem,
        "real_graph_nodes": len(r_g),
        "wgsim_graph_nodes": len(w_g),
        "real_linear_nodes": len(r_l),
        "wgsim_linear_nodes": len(w_l),
        "real_graph_reads": int(r["g_reads"].sum()),
        "wgsim_graph_reads": int(w["g_reads"].sum()),
        "real_mean_ident": float(r["g_ident"][r["g_reads"] > 0].mean()),
        "wgsim_mean_ident": float(w["g_ident"][w["g_reads"] > 0].mean()),
        "graph_jaccard": inter_g / union_g,
        "graph_real_recall": inter_g / len(r_g),
        "linear_jaccard": inter_l / union_l,
        "linear_real_recall": inter_l / len(r_l),
    })

assert rows, "no paired isolates"

fields = list(rows[0].keys())
with open(OUT / "real_vs_wgsim_per_isolate.csv", "w", newline="") as fh:
    wr = csv.DictWriter(fh, fieldnames=fields)
    wr.writeheader()
    wr.writerows(rows)

num_keys = [k for k in fields if k != "isolate"]
summary = {k: {"mean": float(np.mean([r[k] for r in rows])),
               "sd": float(np.std([r[k] for r in rows], ddof=1))}
           for k in num_keys}
summary["n_paired"] = len(rows)
json.dump(summary, open(OUT / "real_vs_wgsim_summary.json", "w"), indent=2)

print(f"paired isolates: {len(rows)}\n")
hdr = ["指标", "真实 reads", "wgsim", "真实−wgsim"]
print("| " + " | ".join(hdr) + " |")
print("|" + "---|" * 4)


def line(name, key, fmt="{:.3f}", diff=True):
    m_r = summary[key.replace("real", "real") if False else _realkey(key)]["mean"]
    m_w = summary[_wgsimkey(key)]["mean"]
    d = m_r - m_w
    print(f"| {name} | {fmt.format(m_r)} | {fmt.format(m_w)} | {d:+.3f} |")


def _realkey(k):
    return k


def _wgsimkey(k):
    return k.replace("real_", "wgsim_")


line("图节点数", "real_graph_nodes", "{:.0f}")
line("线性节点数", "real_linear_nodes", "{:.0f}")
line("图 reads 命中数", "real_graph_reads", "{:.0f}")
line("图平均一致性", "real_mean_ident")
print(f"| 图节点 Jaccard | — | {summary['graph_jaccard']['mean']:.3f} | — |")
print(f"| 图节点真实召回 | — | {summary['graph_real_recall']['mean']:.3f} | — |")
print(f"| 线性节点 Jaccard | — | {summary['linear_jaccard']['mean']:.3f} | — |")
