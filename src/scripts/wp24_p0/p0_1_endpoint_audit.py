#!/usr/bin/env python3
"""P0-1: endpoint synonym/conflict audit and dependence-aware bootstrap.

This script never overwrites the historical phenotype matrix.  It writes:
  * canonical drug mapping and conflict tables;
  * strict/majority/latest deduplication funnels;
  * related-but-distinct endpoint concordance;
  * ST-cluster and drug-cluster bootstrap intervals for frozen OOF contrasts.

Resumability: per-drug bootstrap arrays are checkpointed under
``checkpoints/p0_1_bootstrap/``.  Raw-label aggregation is fast and rerun, but
the expensive bootstrap units are skipped after successful completion.
"""
from __future__ import annotations

import argparse
import csv
import json
import re
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path

import numpy as np
from sklearn.metrics import average_precision_score, cohen_kappa_score

from p0_common import (
    EVID_DIR,
    P0_ROOT,
    atomic_json,
    checkpoint_path,
    groups_for,
    is_done,
    list_oof_tasks,
    load_phenotype_matrix,
    load_st_map,
    log,
    mark_done,
    save_csv,
)

RAW_AST = EVID_DIR / "bvbrc" / "ecoli_ast_lab.jsonl"
OUT = P0_ROOT / "p0_1_endpoints"
OUT.mkdir(parents=True, exist_ok=True)
BOOT_CKPT = P0_ROOT / "checkpoints" / "p0_1_bootstrap"
BOOT_CKPT.mkdir(parents=True, exist_ok=True)

KEEP = {"Resistant": 1, "Susceptible": 0}

# Related endpoints are NOT automatically merged.  These are dependence
# clusters used only for cluster-aware uncertainty and concordance audits.
DRUG_CLUSTERS = {
    "quinolones": [
        "ciprofloxacin", "nalidixic acid", "levofloxacin", "norfloxacin",
        "moxifloxacin", "ofloxacin", "delafloxacin",
    ],
    "aminoglycosides": [
        "gentamicin", "tobramycin", "streptomycin", "kanamycin", "amikacin",
        "netilmicin", "neomycin", "apramycin", "spectinomycin",
    ],
    "penicillins_and_inhibitors": [
        "ampicillin", "amoxicillin", "piperacillin", "carbenicillin",
        "ticarcillin", "ampicillin/sulbactam", "amoxicillin/clavulanic acid",
        "piperacillin/tazobactam", "ticarcillin/clavulanic acid",
        "cefoperazone/sulbactam",
    ],
    "cephalosporins": [
        "ceftazidime", "cefotaxime", "cefuroxime", "cefepime", "cefoxitin",
        "ceftriaxone", "cefazolin", "cephalothin", "cefpodoxime", "cefotetan",
        "cefmetazole", "cefozopran", "cefpirom", "ceftaroline", "ceftobiprole",
        "ceftibuten", "cefalexin", "cefotaxime/clavulanic acid",
        "ceftazidime/clavulanic acid", "cefpodoxime/clavulanic acid",
        "ceftolozane/tazobactam", "cefepime_taniborbactam",
    ],
    "carbapenems_monobactams": [
        "meropenem", "imipenem", "ertapenem", "doripenem", "aztreonam",
        "imipenem/relebactam", "aztreonam/avibactam", "aztreonam/nacubactam",
    ],
    "folate_pathway": [
        "trimethoprim/sulfamethoxazole", "trimethoprim", "sulfamethoxazole",
        "sulfisoxazole",
    ],
    "tetracyclines": [
        "tetracycline", "doxycycline", "minocycline", "oxytetracycline",
    ],
    "phenicols": ["chloramphenicol", "florfenicol"],
    "polymyxins": ["colistin", "polymyxin b"],
    "macrolides_lincosamides": [
        "azithromycin", "erythromycin", "clarithromycin", "clindamycin",
        "spiramycin", "lincomycin",
    ],
    "other": [
        "tigecycline", "fosfomycin", "nitrofurantoin", "rifampin",
        "rifaximin", "fosfomycin",
    ],
}

AMBIGUOUS = {
    "sulfa": "unresolved_sulfonamide_class_not_a_single_drug",
    "beta-lactam": "broad_beta_lactam_class_not_an_endpoint",
    "publicatiion": "not_an_antibiotic_name",
}

SYNONYM_PATTERNS = [
    (re.compile(r"^amoxycillin"), "amoxicillin"),
    (re.compile(r"^naladixic"), "nalidixic"),
    (re.compile(r"^cefalotin$"), "cephalothin"),
    (re.compile(r"^cefalexin$"), "cephalexin"),
    (re.compile(r"^tigecyklin$"), "tigecycline"),
    (re.compile(r"^tetracyklin$"), "tetracycline"),
    (re.compile(r"^polymyxin e$"), "colistin"),
    (re.compile(r"^sulfamethoxazole/trimethoprim$"),
     "trimethoprim/sulfamethoxazole"),
]


def canonical_antibiotic(raw: str) -> tuple[str | None, str]:
    """Return canonical endpoint and mapping note. None means not a drug endpoint."""
    s = (raw or "").replace("\xa0", " ").strip().lower()
    s = s.replace("_", " ")
    s = re.sub(r"\s+", " ", s)
    s = s.replace(" /", "/").replace("/ ", "/")
    if not s:
        return None, "empty_name"
    if s in AMBIGUOUS:
        return None, AMBIGUOUS[s]
    for pat, repl in SYNONYM_PATTERNS:
        s = pat.sub(repl, s)
    # German/abbreviated amoxicillin-clavulanate spellings.
    if re.fullmatch(r"amoxicillin clavulan(?:ic acid|at)", s):
        return "amoxicillin/clavulanic acid", "synonym_or_spelling_normalized"
    if s in {
        "amoxicillin/clavulanic acid",
        "trimethoprim/sulfamethoxazole",
        "cefotaxime/clavulanic acid",
        "ceftazidime/clavulanic acid",
        "cefpodoxime/clavulanic acid",
    }:
        return s, "combination_endpoint"
    return s, "normalized_exact_name"


def parse_date(value: str) -> datetime | None:
    if not value:
        return None
    txt = str(value).strip().replace("Z", "+00:00")
    try:
        return datetime.fromisoformat(txt)
    except Exception:
        m = re.match(r"(\d{4}-\d{2}-\d{2})", txt)
        if m:
            try:
                return datetime.fromisoformat(m.group(1))
            except Exception:
                return None
    return None


def aggregate_labels() -> dict:
    log("P0-1 raw AST aggregation started", "p0_1")
    exact: dict[tuple[str, str], list[tuple]] = defaultdict(list)
    canonical: dict[tuple[str, str], list[tuple]] = defaultdict(list)
    raw_names: Counter[str] = Counter()
    canonical_names: Counter[str] = Counter()
    mapping_rows: list[dict] = []
    mapping_seen: dict[str, tuple[str | None, str]] = {}

    n_total = n_missing_phenotype = n_nonbinary = 0
    n_valid = n_ambiguous_drug = 0
    n_dates = 0

    with RAW_AST.open(encoding="utf-8") as fh:
        for line_no, line in enumerate(fh, 1):
            r = json.loads(line)
            n_total += 1
            raw_ab = r.get("antibiotic", "") or ""
            raw_names[raw_ab] += 1
            canon, note = canonical_antibiotic(raw_ab)
            if raw_ab not in mapping_seen:
                mapping_seen[raw_ab] = (canon, note)
                mapping_rows.append({
                    "raw_antibiotic": raw_ab,
                    "canonical_antibiotic": canon or "",
                    "action": "exclude" if canon is None else "normalize_or_keep",
                    "note": note,
                    "raw_record_count": raw_names[raw_ab],
                })
            ph = r.get("resistant_phenotype")
            if not ph:
                n_missing_phenotype += 1
                continue
            if ph not in KEEP:
                n_nonbinary += 1
                continue
            n_valid += 1
            if canon is None:
                n_ambiguous_drug += 1
                continue
            canonical_names[canon] += 1
            dt = parse_date(r.get("date_inserted", ""))
            n_dates += int(dt is not None)
            rec = (
                KEEP[ph],
                (r.get("testing_standard") or "").strip(),
                r.get("date_inserted", "") or "",
                dt.isoformat() if dt else "",
                r.get("measurement_value", "") or "",
                r.get("laboratory_typing_method", "") or "",
            )
            exact[(r["genome_id"], raw_ab)].append(rec)
            canonical[(r["genome_id"], canon)].append(rec)
            if line_no % 50000 == 0:
                log(f"  parsed {line_no:,}/{n_total:,} raw records", "p0_1")

    # Update mapping counts after full pass.
    count_by_raw = raw_names
    for row in mapping_rows:
        row["raw_record_count"] = count_by_raw[row["raw_antibiotic"]]

    def resolve_groups(groups: dict, label_index: int = 0) -> tuple[dict, list[dict], dict]:
        strict: dict[tuple[str, str], tuple[int, str]] = {}
        majority: dict[tuple[str, str], tuple[int, str]] = {}
        latest: dict[tuple[str, str], tuple[int, str]] = {}
        conflicts: list[dict] = []
        n_same_duplicate = 0
        n_conflict = 0
        n_majority_tie = 0
        n_latest_unresolved = 0

        for (gid, drug), recs in groups.items():
            labels = [x[label_index] for x in recs]
            cnt = Counter(labels)
            standards = sorted({x[1] for x in recs if x[1]})
            std = standards[0] if standards else ""
            if len(cnt) == 1:
                n_same_duplicate += 1
                lab = labels[0]
                strict[(gid, drug)] = (lab, std)
                majority[(gid, drug)] = (lab, std)
            else:
                n_conflict += 1
                conflicts.append({
                    "genome_id": gid,
                    "drug": drug,
                    "n_records": len(recs),
                    "n_resistant": cnt.get(1, 0),
                    "n_susceptible": cnt.get(0, 0),
                    "standards": ";".join(standards),
                    "dates": ";".join(sorted({x[2] for x in recs if x[2]})),
                    "measurement_values": ";".join(str(x[4]) for x in recs[:10]),
                })
                # Strict: drop all conflicting keys.
                # Majority: keep only non-tie votes.
                top = cnt.most_common()
                if len(top) >= 2 and top[0][1] == top[1][1]:
                    n_majority_tie += 1
                else:
                    lab = top[0][0]
                    majority[(gid, drug)] = (lab, std + "|majority")
                # Latest dated record; only accept if one newest date/label wins.
                dated = [x for x in recs if x[3]]
                if dated:
                    max_dt = max(x[3] for x in dated)
                    newest = [x for x in dated if x[3] == max_dt]
                    newest_labels = {x[0] for x in newest}
                    if len(newest_labels) == 1:
                        latest[(gid, drug)] = (next(iter(newest_labels)),
                                               std + "|latest_date")
                    else:
                        n_latest_unresolved += 1
                else:
                    n_latest_unresolved += 1
        stats = {
            "input_genome_drug_keys": len(groups),
            "same_label_duplicate_keys": n_same_duplicate,
            "hard_conflict_keys": n_conflict,
            "strict_kept_keys": len(strict),
            "majority_kept_keys": len(majority),
            "majority_tie_dropped": n_majority_tie,
            "latest_kept_keys": len(latest),
            "latest_unresolved_dropped": n_latest_unresolved,
        }
        return {"strict": strict, "majority": majority, "latest": latest}, conflicts, stats

    resolved_exact, exact_conflicts, exact_stats = resolve_groups(exact)
    resolved_canon, canon_conflicts, canon_stats = resolve_groups(canonical)

    def endpoint_summary(pairs: dict) -> list[dict]:
        per = defaultdict(lambda: {"R": 0, "S": 0, "gids": set()})
        for (gid, drug), (lab, _std) in pairs.items():
            key = "R" if lab == 1 else "S"
            per[drug][key] += 1
            per[drug]["gids"].add(gid)
        rows = []
        for drug, vals in per.items():
            r, s, gids = vals["R"], vals["S"], vals["gids"]
            rows.append({
                "drug": drug,
                "resistant": r,
                "susceptible": s,
                "n_genomes": len(gids),
                "selected_r100_s100": int(r >= 100 and s >= 100),
            })
        rows.sort(key=lambda x: -(x["resistant"] + x["susceptible"]))
        return rows

    strict_rows = []
    for (gid, drug), (lab, std) in sorted(resolved_canon["strict"].items()):
        strict_rows.append({
            "genome_id": gid,
            "canonical_drug": drug,
            "label": "R" if lab == 1 else "S",
            "standard_or_resolution": std,
        })

    save_csv(OUT / "drug_name_mapping.csv",
             ["raw_antibiotic", "canonical_antibiotic", "action", "note",
              "raw_record_count"], mapping_rows)
    save_csv(OUT / "canonical_conflicts.csv",
             ["genome_id", "drug", "n_records", "n_resistant", "n_susceptible",
              "standards", "dates", "measurement_values"], canon_conflicts)
    save_csv(OUT / "canonical_clean_pairs_strict.csv",
             ["genome_id", "canonical_drug", "label",
              "standard_or_resolution"], strict_rows)
    summary_rows = endpoint_summary(resolved_canon["strict"])
    save_csv(OUT / "canonical_endpoint_summary_strict.csv",
             ["drug", "resistant", "susceptible", "n_genomes",
              "selected_r100_s100"], summary_rows)

    selected_canonical = [r["drug"] for r in summary_rows
                          if r["selected_r100_s100"] == 1]
    old_selected = json.loads(
        (EVID_DIR / "bvbrc" / "selected_antibiotics.json").read_text(encoding="utf-8"))

    audit = {
        "raw_file": str(RAW_AST),
        "raw_records": n_total,
        "missing_phenotype": n_missing_phenotype,
        "intermediate_or_other_phenotype": n_nonbinary,
        "binary_phenotype_records": n_valid,
        "ambiguous_drug_binary_records_excluded": n_ambiguous_drug,
        "parseable_dates": n_dates,
        "exact_name_resolution": exact_stats,
        "canonical_name_resolution": canon_stats,
        "old_selected_endpoint_count": len(old_selected),
        "canonical_selected_endpoint_count": len(selected_canonical),
        "old_selected_endpoints": old_selected,
        "canonical_selected_endpoints": selected_canonical,
        "merged_old_endpoints": {
            "amoxicillin/clavulanic acid": [
                "amoxicillin/clavulanic acid",
                "amoxycillin_clavulanic_acid",
                "amoxicillin_clavulanat",
            ],
            "trimethoprim/sulfamethoxazole": [
                "trimethoprim/sulfamethoxazole",
                "sulfamethoxazole/trimethoprim",
            ],
        },
    }
    atomic_json(OUT / "p0_1_label_funnel.json", audit)
    log(f"label audit: {canon_stats}", "p0_1")
    return audit


def endpoint_concordance() -> list[dict]:
    antibiotics, _gids, pheno = load_phenotype_matrix()
    cluster_of = {}
    for cluster, drugs in DRUG_CLUSTERS.items():
        for d in drugs:
            cluster_of[d] = cluster
    rows = []
    for cluster, drugs in DRUG_CLUSTERS.items():
        present = [d for d in drugs if d in antibiotics]
        for i, a in enumerate(present):
            for b in present[i + 1:]:
                ya, yb, ga = [], [], []
                for gid, r in pheno.items():
                    x, y = r.get(a, "").strip(), r.get(b, "").strip()
                    if x in {"0", "1"} and y in {"0", "1"}:
                        ya.append(int(x)); yb.append(int(y)); ga.append(gid)
                if len(ya) < 100 or len(set(ya)) < 2 or len(set(yb)) < 2:
                    continue
                agree = float(np.mean(np.array(ya) == np.array(yb)))
                kappa = float(cohen_kappa_score(ya, yb))
                both_r = sum(x == 1 and y == 1 for x, y in zip(ya, yb))
                rows.append({
                    "cluster": cluster,
                    "drug_a": a,
                    "drug_b": b,
                    "shared_labeled_genomes": len(ya),
                    "agreement": round(agree, 6),
                    "cohen_kappa": round(kappa, 6),
                    "both_resistant": both_r,
                    "note": "related but distinct endpoints; do not merge solely from this concordance",
                })
    rows.sort(key=lambda r: (r["cluster"], -r["shared_labeled_genomes"]))
    save_csv(OUT / "related_endpoint_concordance.csv",
             ["cluster", "drug_a", "drug_b", "shared_labeled_genomes",
              "agreement", "cohen_kappa", "both_resistant", "note"], rows)
    log(f"endpoint concordance pairs={len(rows)}", "p0_1")
    return rows


def _ap(y: np.ndarray, p: np.ndarray) -> float:
    if len(np.unique(y)) < 2:
        return np.nan
    return float(average_precision_score(y, p))


def bootstrap_one(npz_path: Path, b: int, seed: int) -> dict:
    file_key = npz_path.stem
    done_json = checkpoint_path("p0_1_bootstrap", file_key)
    arr_path = BOOT_CKPT / f"{file_key}.npz"

    d = np.load(npz_path, allow_pickle=True)
    drug = str(d["antibiotic"]) if "antibiotic" in d else file_key
    if is_done("p0_1_bootstrap", file_key) and arr_path.exists():
        cached = np.load(arr_path)
        point = (json.loads(str(cached["point_json"]))
                 if "point_json" in cached else {})
        point["drug"] = drug
        return {"drug": drug, "file_key": file_key,
                "st_diff": cached["st_diff"], "isolate_diff": cached["isolate_diff"],
                "point": point}

    y = d["y"].astype(int)
    pg = d["graph"].astype(float)
    pl = d["linear"].astype(float)
    gids = [str(x) for x in d["gids"]]
    st_map = load_st_map()
    groups = groups_for(gids, st_map)
    uniq, inv = np.unique(groups, return_inverse=True)
    group_rows = [np.flatnonzero(inv == i) for i in range(len(uniq))]
    rng = np.random.default_rng(seed + abs(hash(drug)) % 100000)

    st_diff = np.full(b, np.nan)
    iso_diff = np.full(b, np.nan)
    n = len(y)
    for bi in range(b):
        chosen_groups = rng.integers(0, len(group_rows), len(group_rows))
        idx = np.concatenate([group_rows[i] for i in chosen_groups])
        if len(np.unique(y[idx])) == 2:
            st_diff[bi] = _ap(y[idx], pg[idx]) - _ap(y[idx], pl[idx])
        idx_iso = rng.integers(0, n, n)
        if len(np.unique(y[idx_iso])) == 2:
            iso_diff[bi] = (_ap(y[idx_iso], pg[idx_iso])
                            - _ap(y[idx_iso], pl[idx_iso]))

    point = {
        "n": n,
        "n_resistant": int(y.sum()),
        "n_st_groups": int(len(uniq)),
        "graph_ap": _ap(y, pg),
        "linear_ap": _ap(y, pl),
        "diff_graph_minus_linear": _ap(y, pg) - _ap(y, pl),
        "st_diff_ci95": [float(np.nanpercentile(st_diff, 2.5)),
                         float(np.nanpercentile(st_diff, 97.5))],
        "isolate_diff_ci95": [float(np.nanpercentile(iso_diff, 2.5)),
                              float(np.nanpercentile(iso_diff, 97.5))],
        "st_valid_bootstraps": int(np.isfinite(st_diff).sum()),
    }
    point["drug"] = drug
    point["file_key"] = file_key
    tmp_arr = arr_path.with_suffix(".tmp.npz")
    np.savez_compressed(tmp_arr, st_diff=st_diff, isolate_diff=iso_diff,
                        point_json=json.dumps(point))
    tmp_arr.replace(arr_path)
    mark_done("p0_1_bootstrap", file_key, point)
    log(f"  bootstrap {drug}: diff={point['diff_graph_minus_linear']:+.3f} "
        f"ST-CI [{point['st_diff_ci95'][0]:+.3f},{point['st_diff_ci95'][1]:+.3f}]",
        "p0_1")
    return {"drug": drug, "file_key": file_key,
            "st_diff": st_diff, "isolate_diff": iso_diff, "point": point}


def cluster_bootstrap(b: int) -> dict:
    tasks = list_oof_tasks()
    results = []
    for i, p in enumerate(tasks, 1):
        log(f"bootstrap task {i}/{len(tasks)}: {p.stem}", "p0_1")
        results.append(bootstrap_one(p, b, 20261225))

    drugs = [r["drug"] for r in results]
    st_mat = np.vstack([r["st_diff"] for r in results])
    iso_mat = np.vstack([r["isolate_diff"] for r in results])
    np.savez_compressed(OUT / "p0_1_bootstrap_matrices.npz",
                        drugs=np.array(drugs), st_diff=st_mat,
                        isolate_diff=iso_mat)

    # Standard endpoint macro bootstrap: average valid per-drug replicates.
    macro_st = np.nanmean(st_mat, axis=0)
    macro_iso = np.nanmean(iso_mat, axis=0)

    # Drug-cluster bootstrap.  First resample broad mechanism clusters, then one
    # endpoint within each selected cluster.  This is deliberately conservative
    # and is reported alongside, not instead of, endpoint-level results.
    cluster_names = sorted({c for c, ds in DRUG_CLUSTERS.items()
                            if any(d in drugs for d in ds)})
    drug_to_cluster = {}
    for c, ds in DRUG_CLUSTERS.items():
        for d in ds:
            if d in drugs:
                drug_to_cluster[d] = c
    by_cluster = {c: [i for i, d in enumerate(drugs)
                      if drug_to_cluster.get(d) == c] for c in cluster_names}
    rng = np.random.default_rng(20261226)
    hierarchical = np.full(b, np.nan)
    endpoint_resample = np.full(b, np.nan)
    for bi in range(b):
        chosen_clusters = rng.choice(cluster_names, size=len(cluster_names), replace=True)
        vals = []
        for c in chosen_clusters:
            candidates = by_cluster[c]
            di = candidates[rng.integers(0, len(candidates))]
            vals.append(st_mat[di, bi])
        hierarchical[bi] = np.nanmean(vals)
        endpoint_resample[bi] = np.nanmean(
            st_mat[rng.integers(0, len(drugs), len(drugs)), bi])

    per_drug = {r["drug"]: r["point"] for r in results}
    summary = {
        "n_drugs": len(drugs),
        "n_bootstrap": b,
        "macro_point_diff": float(np.mean([r["point"]["diff_graph_minus_linear"]
                                           for r in results])),
        "macro_st_cluster_bootstrap_ci95": [
            float(np.nanpercentile(macro_st, 2.5)),
            float(np.nanpercentile(macro_st, 97.5))],
        "macro_isolate_bootstrap_ci95": [
            float(np.nanpercentile(macro_iso, 2.5)),
            float(np.nanpercentile(macro_iso, 97.5))],
        "endpoint_resample_st_ci95": [
            float(np.nanpercentile(endpoint_resample, 2.5)),
            float(np.nanpercentile(endpoint_resample, 97.5))],
        "broad_drug_cluster_hierarchical_ci95": [
            float(np.nanpercentile(hierarchical, 2.5)),
            float(np.nanpercentile(hierarchical, 97.5))],
        "drug_clusters": {c: [drugs[i] for i in idxs]
                          for c, idxs in by_cluster.items()},
        "per_drug": per_drug,
        "interpretation": (
            "ST bootstrap accounts for related isolates; endpoint/drug-cluster "
            "resampling accounts for correlated antibiotic tasks. CIs from only "
            f"{len(cluster_names)} broad drug clusters are coarse."
        ),
    }
    atomic_json(OUT / "p0_1_cluster_bootstrap.json", summary)
    log("P0-1 cluster bootstrap complete", "p0_1")
    return summary


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bootstraps", type=int, default=1000)
    ap.add_argument("--skip-raw", action="store_true")
    args = ap.parse_args()

    if not args.skip_raw or not (OUT / "p0_1_label_funnel.json").exists():
        aggregate_labels()
    endpoint_concordance()
    cluster_bootstrap(args.bootstraps)
    log(f"outputs in {OUT}", "p0_1")


if __name__ == "__main__":
    main()
