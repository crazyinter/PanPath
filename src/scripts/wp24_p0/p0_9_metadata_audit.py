#!/usr/bin/env python3
"""P0-9: audit available batch/time metadata for lab/year generalization.

BV-BRC AST export contains ``date_inserted``, ``testing_standard`` and
``laboratory_typing_method`` but not submitting laboratory, collection year,
hospital or city.  This script quantifies that limitation and summarizes the
available proxy variables.  ``date_inserted`` is database insertion time and
must not be interpreted as specimen collection or resistance-surveillance year.
"""
from __future__ import annotations

import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

from p0_common import EVID_DIR, P0_ROOT, atomic_json, log

OUT = P0_ROOT / "p0_9_metadata_audit"
OUT.mkdir(parents=True, exist_ok=True)
RAW = EVID_DIR / "bvbrc" / "ecoli_ast_lab.jsonl"
COHORT = EVID_DIR / "bvbrc" / "full_cohort.csv"
PAIRS = P0_ROOT / "p0_1_endpoints" / "canonical_clean_pairs_strict.csv"


def year_of(s: str) -> str:
    return s[:4] if isinstance(s, str) and len(s) >= 4 and s[:4].isdigit() else "missing"


def main() -> None:
    cohort = set()
    with COHORT.open(encoding="utf-8-sig", newline="") as fh:
        for r in csv.DictReader(fh):
            cohort.add(str(r["genome_id"]))

    n = 0
    gids = set()
    gids_cohort = set()
    standards = Counter()
    methods = Counter()
    years = Counter()
    phenotype = Counter()
    missing = Counter()
    # genome -> min/max insertion date and set of standards/methods
    gmin: dict[str, str] = {}
    gmax: dict[str, str] = {}
    gstd: dict[str, set] = defaultdict(set)
    gmethod: dict[str, set] = defaultdict(set)

    with RAW.open(encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            o = json.loads(line)
            n += 1
            gid = str(o.get("genome_id", ""))
            gids.add(gid)
            if gid in cohort:
                gids_cohort.add(gid)
            for key in ("testing_standard", "laboratory_typing_method", "date_inserted",
                        "resistant_phenotype", "genome_id", "antibiotic"):
                if not str(o.get(key, "")).strip():
                    missing[key] += 1
            standards[str(o.get("testing_standard", "")).strip() or "missing"] += 1
            methods[str(o.get("laboratory_typing_method", "")).strip() or "missing"] += 1
            phenotype[str(o.get("resistant_phenotype", "")).strip() or "missing"] += 1
            date = str(o.get("date_inserted", ""))
            years[year_of(date)] += 1
            if gid:
                if gid not in gmin or (date and date < gmin[gid]):
                    gmin[gid] = date
                if gid not in gmax or (date and date > gmax[gid]):
                    gmax[gid] = date
                if o.get("testing_standard"):
                    gstd[gid].add(str(o["testing_standard"]).strip())
                if o.get("laboratory_typing_method"):
                    gmethod[gid].add(str(o["laboratory_typing_method"]).strip())

    multi_standard = sum(len(v) > 1 for v in gstd.values())
    multi_method = sum(len(v) > 1 for v in gmethod.values())
    span_years = Counter()
    for gid in gmin:
        a, b = gmin.get(gid, ""), gmax.get(gid, "")
        if len(a) >= 4 and len(b) >= 4 and a[:4].isdigit() and b[:4].isdigit():
            span_years[int(b[:4]) - int(a[:4])] += 1
        else:
            span_years["missing"] += 1

    # Strict canonical label pairs joined to available insertion metadata.
    pair_n = 0
    pair_cohort = 0
    pair_years = Counter()
    pair_methods = Counter()
    pair_standards = Counter()
    if PAIRS.exists():
        # Build gid -> first available record metadata; label-specific join is
        # intentionally not claimed because duplicate AST records were collapsed.
        with PAIRS.open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                pair_n += 1
                gid = r["genome_id"]
                if gid in cohort:
                    pair_cohort += 1
                pair_years[year_of(gmin.get(gid, ""))] += 1
                pair_standards[next(iter(gstd.get(gid, {"missing"})))] += 1
                pair_methods[next(iter(gmethod.get(gid, {"missing"})))] += 1

    result = {
        "raw_ast_records": n,
        "unique_genome_ids": len(gids),
        "cohort_genome_ids": len(cohort),
        "raw_genomes_in_model_cohort": len(gids_cohort),
        "missing_field_counts": dict(missing),
        "testing_standard_counts": dict(standards.most_common()),
        "laboratory_method_counts": dict(methods.most_common()),
        "insertion_year_counts": dict(sorted(years.items())),
        "phenotype_counts": dict(phenotype.most_common()),
        "genomes_with_multiple_testing_standards": multi_standard,
        "genomes_with_multiple_laboratory_methods": multi_method,
        "genome_insertion_year_span_counts": {str(k): v for k, v in span_years.most_common(20)},
        "strict_canonical_pairs": pair_n,
        "strict_pairs_in_model_cohort": pair_cohort,
        "strict_pair_first_insertion_year_proxy": dict(sorted(pair_years.items())),
        "strict_pair_first_standard_proxy": dict(pair_standards.most_common()),
        "strict_pair_first_method_proxy": dict(pair_methods.most_common()),
        "available_true_submitting_laboratory_field": False,
        "available_specimen_collection_year_field": False,
        "interpretation": (
            "A submitting-laboratory or collection-year grouped holdout cannot be "
            "constructed from the retained fields. date_inserted is a database load "
            "timestamp and testing_standard/method describe assay standard/type, not "
            "submission site or patient time. Method/standard stratification can be "
            "reported as an assay-protocol sensitivity analysis but is not a lab/year "
            "generalization test."
        ),
    }
    atomic_json(OUT / "p0_9_metadata_audit.json", result)

    for name, counter in [
        ("testing_standard_counts.csv", standards),
        ("laboratory_method_counts.csv", methods),
        ("insertion_year_counts.csv", years),
        ("phenotype_counts.csv", phenotype),
    ]:
        with (OUT / name).open("w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["category", "count"])
            for k, v in counter.most_common():
                w.writerow([k, v])
    log(f"P0-9 metadata audit complete: {n} records, {len(gids)} genomes", "p0_9")


if __name__ == "__main__":
    main()
