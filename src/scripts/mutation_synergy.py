#!/usr/bin/env python3
"""WP10 #4: mutation synergy and dose effect at gyrA/parC/parE for ciprofloxacin.

- derive wild-type amino acids from the reference protein fasta
- classify each genome's gyrA / parC / parE mutation status
- mutually exclusive groups: none, gyrA-only, parC-only, both
- resistance rate per group with Wilson 95% CI
- dose effect: resistance rate vs number of mutated sites
- specific gyrA83 x parC80 combinations
"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable project root ---

import csv
import json
from pathlib import Path

import numpy as np
from scipy import stats

BASE = _ROOT
OUT = BASE / "data/05_results/wp10_extension"
MUTDIR = (_WORK / "panpath_anchor/mutation")
SITES = {"gyrA": [83, 87], "parC": [80, 84], "parE": [476]}


def read_fasta(path):
    seq = []
    for line in open(path):
        if not line.startswith(">"):
            seq.append(line.strip())
    return "".join(seq)


def wilson_ci(k, n, z=1.96):
    if n == 0:
        return [None, None]
    p = k / n
    denom = 1 + z * z / n
    center = (p + z * z / (2 * n)) / denom
    half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / denom
    return [float(center - half), float(center + half)]


def main():
    # wild-type residues
    wt = {}
    for gene, sites in SITES.items():
        prot = read_fasta(MUTDIR / f"{gene}_protein_sequence.fasta")
        for s in sites:
            wt[f"{gene}_{s}"] = prot[s - 1]
    print("wild-type:", wt)

    # mutations
    muts = {}
    with open(BASE / "data/05_results/wp5_mutation/full_mutations.csv") as fh:
        for r in csv.DictReader(fh):
            muts[r["genome_id"]] = r

    # ciprofloxacin phenotype
    pheno = {}
    with open(BASE / "data/04_external/bvbrc/phenotype_matrix.csv") as fh:
        for r in csv.DictReader(fh):
            pheno[r["genome_id"]] = r["ciprofloxacin"].strip()

    def is_mut(gid, col):
        v = muts[gid][col]
        return v != "NA" and v != wt[col]

    rows = []
    for gid in muts:
        if gid not in pheno or pheno[gid] not in ("0", "1"):
            continue
        gyrA_m = any(is_mut(gid, f"gyrA_{s}") for s in SITES["gyrA"])
        parC_m = any(is_mut(gid, f"parC_{s}") for s in SITES["parC"])
        parE_m = any(is_mut(gid, f"parE_{s}") for s in SITES["parE"])
        n_sites = sum(is_mut(gid, c) for c in wt)
        if gyrA_m and parC_m:
            grp = "both_gyrA_parC"
        elif gyrA_m:
            grp = "gyrA_only"
        elif parC_m:
            grp = "parC_only"
        else:
            grp = "none"
        rows.append({
            "gid": gid, "y": int(pheno[gid]), "gyrA": gyrA_m,
            "parC": parC_m, "parE": parE_m, "group": grp,
            "n_mut_sites": n_sites,
            "gyrA83": muts[gid]["gyrA_83"], "parC80": muts[gid]["parC_80"],
        })

    n_total = len(rows)
    y = np.array([r["y"] for r in rows])

    # mutually exclusive groups
    group_stats = {}
    for grp in ["none", "gyrA_only", "parC_only", "both_gyrA_parC"]:
        sub = [r for r in rows if r["group"] == grp]
        k = sum(r["y"] for r in sub)
        n = len(sub)
        group_stats[grp] = {
            "n": n, "n_resistant": k,
            "resistance_rate": (k / n) if n else None,
            "wilson95_ci": wilson_ci(k, n),
        }

    # Cochran-Armitage style: dose effect by number of mutated sites
    dose_stats = {}
    for d in sorted(set(r["n_mut_sites"] for r in rows)):
        sub = [r for r in rows if r["n_mut_sites"] == d]
        k = sum(r["y"] for r in sub)
        n = len(sub)
        dose_stats[str(d)] = {
            "n": n, "n_resistant": k,
            "resistance_rate": (k / n) if n else None,
            "wilson95_ci": wilson_ci(k, n),
        }
    # Spearman correlation between mutated-site count and resistance
    nmut = np.array([r["n_mut_sites"] for r in rows])
    spear = stats.spearmanr(nmut, y)

    # specific gyrA83 x parC80 combos (WT residue vs any substitution)
    combo_stats = {}
    for g83 in sorted(set(r["gyrA83"] for r in rows)):
        for p80 in sorted(set(r["parC80"] for r in rows)):
            sub = [r for r in rows if r["gyrA83"] == g83 and r["parC80"] == p80]
            if len(sub) < 20:
                continue
            k = sum(r["y"] for r in sub)
            combo_stats[f"gyrA83={g83}|parC80={p80}"] = {
                "n": len(sub), "n_resistant": k,
                "resistance_rate": k / len(sub),
            }

    # chi-square test of group association
    contingency = []
    for grp in ["none", "gyrA_only", "parC_only", "both_gyrA_parC"]:
        sub = [r for r in rows if r["group"] == grp]
        contingency.append([sum(r["y"] for r in sub),
                            len(sub) - sum(r["y"] for r in sub)])
    chi2, p_chi, dof, _ = stats.chi2_contingency(np.array(contingency))

    result = {
        "n_genomes_with_cipro_label": n_total,
        "wild_type": wt,
        "group_stats": group_stats,
        "dose_by_n_mut_sites": dose_stats,
        "spearman_sites_vs_resistance": {
            "rho": float(spear.statistic), "p": float(spear.pvalue)},
        "specific_gyrA83_parC80": combo_stats,
        "chi_square_groups": {"chi2": float(chi2), "p": float(p_chi), "dof": int(dof)},
    }
    json.dump(result, open(OUT / "mutation_synergy.json", "w"), indent=2)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
