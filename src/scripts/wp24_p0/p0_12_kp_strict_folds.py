#!/usr/bin/env python3
"""P0-12 strict fold-specific Klebsiella reference rebuild.

For every lineage-disjoint global fold, PPanGGOLiN clustering/partition,
representative sequences and minimap2 index are rebuilt from training genomes
only. Both training and held-out simulated reads are mapped to that fold
index, and persistent+shell versus persistent presence models are evaluated.

The script is checkpointed at fold construction and per-genome evidence level.
Rerunning the same command resumes completed units.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
import subprocess
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score

ROOT = Path(os.environ.get("PANPATH_ROOT") or Path(__file__).resolve().parents[3])
KP = ROOT / "data" / "07_kpneumoniae"
OUT = ROOT / "data" / "05_results" / "wp24_p0_controls" / "p0_12_kp_strict"
WORK = OUT / "work"
EVID = OUT / "evidence"
PRED = OUT / "predictions"
LOGDIR = OUT / "logs"
for d in (OUT, WORK, EVID, PRED, LOGDIR):
    d.mkdir(parents=True, exist_ok=True)

SEED = 2026122712
N_PAIRS = 300_000
N_BOOT = 2000
MM = "/root/miniforge3/envs/panpath-graph/bin/minimap2"
WGSIM = "/usr/bin/wgsim"
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def log(msg: str) -> None:
    line = f"{time.strftime('%Y-%m-%d %H:%M:%S')} {msg}"
    print(line, flush=True)
    with (OUT / "run.log").open("a", encoding="utf-8") as fh:
        fh.write(line + "\n")


def read_csv(path: Path, delimiter: str = ",") -> list[dict]:
    with path.open(newline="", encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh, delimiter=delimiter))


def load_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    name = None
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif name is not None:
                seqs[name].append(line)
    return {k: "".join(v).upper() for k, v in seqs.items()}


def atomic_savez(path: Path, **arrays) -> None:
    tmp = path.with_suffix(path.suffix + ".tmp.npz")
    np.savez_compressed(tmp, **arrays)
    tmp.replace(path)


def build_global_folds(n_folds: int) -> tuple[list[str], np.ndarray, dict]:
    fold_path = OUT / "global_folds.csv"
    if fold_path.exists():
        rows = read_csv(fold_path)
        gids = [r["genome_id"] for r in rows]
        folds = np.asarray([int(r["fold"]) for r in rows])
        meta = json.loads((OUT / "fold_assignment.json").read_text(encoding="utf-8"))
        return gids, folds, meta

    cohort = [r["genome_id"] for r in read_csv(KP / "kp_cohort.csv")]
    st_map: dict[str, str] = {}
    st_path = KP / "kp_mlst.tsv"
    with st_path.open(encoding="utf-8") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 3 and p[2]:
                st_map[Path(p[0]).stem] = p[2]

    pheno_rows = read_csv(KP / "kp_phenotype_matrix.csv")
    pheno = {r["genome_id"]: r for r in pheno_rows}
    antibiotics = [c for c in pheno_rows[0] if c != "genome_id"]

    groups: dict[str, list[str]] = defaultdict(list)
    for gid in cohort:
        groups[st_map.get(gid, f"UNTYPED::{gid}")].append(gid)

    # Deterministic lineage-bin packing. Label counts are balancing targets,
    # but no genome/group is ever split across folds.
    ordered_groups = sorted(groups.items(), key=lambda kv: (-len(kv[1]), kv[0]))
    fold_size = [0] * n_folds
    fold_r = {ab: [0] * n_folds for ab in antibiotics}
    assignment: dict[str, int] = {}
    rng = np.random.default_rng(SEED)

    for st, members in ordered_groups:
        # Primary objective is lineage-safe size balancing. Label counts are
        # used only as deterministic tie-breakers among currently smallest folds.
        min_size = min(fold_size)
        candidate_ks = [k for k, size in enumerate(fold_size) if size == min_size]

        def label_tiebreak(k: int) -> float:
            score = 0.0
            for ab in antibiotics:
                group_r = sum(
                    1 for gid in members
                    if pheno.get(gid, {}).get(ab, "").strip() == "1"
                )
                score += abs(fold_r[ab][k] + group_r)
            return score

        k = min(candidate_ks, key=lambda x: (label_tiebreak(x), x))
        for gid in members:
            assignment[gid] = k
            fold_size[k] += 1
            for ab in antibiotics:
                if pheno.get(gid, {}).get(ab, "").strip() == "1":
                    fold_r[ab][k] += 1

    folds = np.asarray([assignment[g] for g in cohort], dtype=int)
    with fold_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["genome_id", "fold", "st"])
        for gid in cohort:
            w.writerow([gid, assignment[gid], st_map.get(gid, "UNTYPED")])

    meta = {
        "seed": SEED,
        "n_genomes": len(cohort),
        "n_groups": len(groups),
        "group_rule": "known MLST ST; each missing/untyped isolate is a singleton",
        "fold_sizes": fold_size,
        "resistant_counts": fold_r,
        "antibiotics": antibiotics,
    }
    (OUT / "fold_assignment.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    return cohort, folds, meta


def run_cmd(cmd: list[str], log_file: Path, cwd: Path | None = None) -> None:
    log(f"RUN {' '.join(cmd)}")
    with log_file.open("a", encoding="utf-8") as fh:
        proc = subprocess.run(cmd, cwd=cwd, stdout=fh, stderr=subprocess.STDOUT, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"command failed ({proc.returncode}); see {log_file}")


def build_fold_reference(k: int, train_gids: list[str], ppan_threads: int = 12) -> tuple[list[str], np.ndarray]:
    fdir = WORK / f"fold_{k}"
    table_dir = fdir / "ppanggolin" / "table"
    node_fasta = fdir / "node_rep.fasta"
    mapping = fdir / "anchor_mapping.csv.gz"
    mmi = fdir / "node_rep.mmi"
    done = fdir / "reference_done.json"

    if not done.exists():
        fdir.mkdir(parents=True, exist_ok=True)
        list_path = fdir / "train_fasta_list.tsv"
        expected_tables = len(train_gids)
        existing_tables = len(list(table_dir.glob("*.tsv"))) if table_dir.exists() else 0
        if existing_tables < expected_tables:
            with list_path.open("w", encoding="utf-8") as fh:
                for gid in train_gids:
                    fasta = KP / "fasta" / f"{gid}.fasta"
                    if not fasta.exists():
                        fasta = KP / "fasta" / f"{gid}.fna"
                    if not fasta.exists():
                        raise FileNotFoundError(fasta)
                    fh.write(f"{gid}\t{fasta.as_posix()}\n")
            run_cmd([
                "bash", "-lc",
                "source /root/miniforge3/etc/profile.d/conda.sh && conda activate panpath-graph && "
                f"ppanggolin workflow --fasta {list_path.as_posix()} "
                f"-o {(fdir / 'ppanggolin').as_posix()} -c {ppan_threads} -f"
            ], LOGDIR / f"fold_{k}_ppanggolin.log")
        else:
            log(f"fold {k}: reuse complete PPanGGOLiN table directory ({existing_tables} genomes)")

        family_order: list[str] = []
        seen: set[str] = set()
        representative: dict[str, tuple[str, str, int, int, str]] = {}
        records = []
        for tf in sorted(table_dir.glob("*.tsv")):
            genome = tf.stem
            with tf.open(newline="", encoding="utf-8") as fh:
                for row in csv.DictReader(fh, delimiter="\t"):
                    fam = row["family"]
                    if fam not in seen:
                        seen.add(fam)
                        family_order.append(fam)
                        representative[fam] = (
                            genome, row["contig"], int(row["start"]),
                            int(row["stop"]), row["strand"]
                        )
                    records.append((genome, fam, row["partition"], row["contig"],
                                    int(row["start"]), int(row["stop"]), row["strand"]))

        fam_to_node = {f: i for i, f in enumerate(family_order)}
        node_seqs: list[str | None] = [None] * len(family_order)
        rep_by_genome: dict[str, list] = defaultdict(list)
        for fam, (genome, contig, lo, hi, strand) in representative.items():
            rep_by_genome[genome].append((fam, contig, lo, hi, strand))

        # Load each source assembly once and fill all representative CDS.
        for genome, items in rep_by_genome.items():
            fasta = KP / "fasta" / f"{genome}.fasta"
            if not fasta.exists():
                fasta = KP / "fasta" / f"{genome}.fna"
            seqs = load_fasta(fasta)
            for fam, contig, lo, hi, strand in items:
                seq = seqs[contig][min(lo, hi) - 1:max(lo, hi)]
                if strand == "-":
                    seq = seq.translate(COMP)[::-1]
                node_seqs[fam_to_node[fam]] = seq

        missing = [i for i, seq in enumerate(node_seqs) if seq is None]
        if missing:
            raise RuntimeError(f"fold {k}: missing {len(missing)} representative sequences")

        with node_fasta.open("w", encoding="utf-8") as out:
            for idx, seq in enumerate(node_seqs):
                out.write(f">node_{idx}\n")
                for i in range(0, len(seq), 60):
                    out.write(seq[i:i + 60] + "\n")

        with gzip.open(mapping, "wt", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["genome", "family", "node", "partition", "contig", "start", "stop", "strand"])
            fam_to_node = {f: i for i, f in enumerate(family_order)}
            for genome, fam, part, contig, lo, hi, strand in records:
                w.writerow([genome, fam, fam_to_node[fam], part, contig, lo, hi, strand])

        run_cmd([MM, "-d", str(mmi), str(node_fasta)], LOGDIR / f"fold_{k}_minimap_index.log")
        partitions = []
        part_of = {}
        for _, fam, part, *_ in records:
            part_of[fam] = part
        partitions = [part_of[f] for f in family_order]
        counts = {p: partitions.count(p) for p in sorted(set(partitions))}
        done.write_text(json.dumps({
            "n_families": len(family_order),
            "partition_counts": counts,
            "node_fasta": str(node_fasta),
            "mapping": str(mapping),
            "mmi": str(mmi),
        }, indent=2), encoding="utf-8")
        log(f"fold {k} reference complete: {len(family_order)} families {counts}")

    meta = json.loads(done.read_text(encoding="utf-8"))
    partitions = []
    with gzip.open(mapping, "rt", encoding="utf-8") as fh:
        fam_part = {}
        for r in csv.DictReader(fh):
            fam_part[int(r["node"])] = r["partition"]
        partitions = [fam_part[i] for i in range(meta["n_families"])]
    return partitions, np.asarray(partitions)


def parse_paf(stdout: str, n_nodes: int) -> np.ndarray:
    best: dict[str, tuple[str, int]] = {}
    for line in stdout.splitlines():
        p = line.split("\t")
        if len(p) < 11 or not p[5].startswith("node_"):
            continue
        q, target, matches = p[0], p[5], int(p[9])
        if q not in best or matches > best[q][1]:
            best[q] = (target, matches)
    counts = np.zeros(n_nodes, dtype=np.int32)
    for target, _ in best.values():
        counts[int(target.split("_", 1)[1])] += 1
    return counts


def map_isolate(k: int, gid: str, n_nodes: int, mmi: Path, map_threads: int = 4) -> np.ndarray:
    out = EVID / f"fold{k}" / f"{gid}.npz"
    out.parent.mkdir(parents=True, exist_ok=True)
    if out.exists():
        with np.load(out) as d:
            return d["g_reads"]

    fasta = KP / "fasta" / f"{gid}.fasta"
    if not fasta.exists():
        fasta = KP / "fasta" / f"{gid}.fna"
    tmpdir = WORK / f"fold_{k}" / "reads"
    tmpdir.mkdir(parents=True, exist_ok=True)
    r1 = tmpdir / f"{gid}.R1.fastq"
    try:
        run_cmd([WGSIM, "-e", "0.01", "-d", "350", "-1", "150", "-2", "150",
                 "-N", str(N_PAIRS), str(fasta), str(r1), "/dev/null"],
                LOGDIR / f"fold_{k}_wgsim.log")
        proc = subprocess.run([MM, "-t", str(map_threads), "-N", "30", "--secondary=yes",
                               str(mmi), str(r1)],
                              capture_output=True, text=True, check=True)
        reads = parse_paf(proc.stdout, n_nodes)
        atomic_savez(out, g_reads=reads, target_pairs=np.int64(N_PAIRS),
                     source_fasta=str(fasta))
        return reads
    finally:
        r1.unlink(missing_ok=True)


def cluster_bootstrap_delta(y, p_ps, p_p, groups, n_boot: int, seed: int) -> dict:
    rng = np.random.default_rng(seed)
    ugroups = np.unique(groups)
    group_idx = {g: np.flatnonzero(groups == g) for g in ugroups}
    deltas = []
    for _ in range(n_boot):
        chosen = rng.choice(ugroups, size=len(ugroups), replace=True)
        idx = np.concatenate([group_idx[g] for g in chosen])
        if len(np.unique(y[idx])) < 2:
            continue
        a_ps = average_precision_score(y[idx], p_ps[idx])
        a_p = average_precision_score(y[idx], p_p[idx])
        deltas.append(a_ps - a_p)
    arr = np.asarray(deltas)
    return {
        "valid_bootstraps": int(len(arr)),
        "delta_mean": float(arr.mean()) if len(arr) else None,
        "ci95": [float(np.quantile(arr, 0.025)), float(np.quantile(arr, 0.975))] if len(arr) else [None, None],
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    ap.add_argument("--prepare-only", action="store_true")
    ap.add_argument("--fold-indices", default="",
                    help="comma-separated fold IDs for parallel workers; default all folds")
    ap.add_argument("--ppan-threads", type=int, default=8)
    ap.add_argument("--map-threads", type=int, default=4)
    ap.add_argument("--no-aggregate", action="store_true",
                    help="build/map selected folds but do not compute final pooled metrics")
    ap.add_argument("--aggregate-only", action="store_true",
                    help="skip mapping and aggregate completed fold feature matrices")
    args = ap.parse_args()

    gids, folds, meta = build_global_folds(args.folds)
    log(f"global folds prepared: {meta['fold_sizes']}; groups={meta['n_groups']}")
    if args.prepare_only:
        return

    if args.aggregate_only:
        selected_folds: list[int] = []
    elif args.fold_indices.strip():
        selected_folds = [int(x) for x in args.fold_indices.split(",") if x.strip()]
        invalid = [k for k in selected_folds if not 0 <= k < args.folds]
        if invalid or len(set(selected_folds)) != len(selected_folds):
            raise ValueError(f"invalid/duplicate --fold-indices: {args.fold_indices}")
    else:
        selected_folds = list(range(args.folds))
    gid_index = {g: i for i, g in enumerate(gids)}
    pheno_rows = read_csv(KP / "kp_phenotype_matrix.csv")
    pheno = {r["genome_id"]: r for r in pheno_rows}
    antibiotics = meta["antibiotics"]

    all_rows = []
    details = {"seed": SEED, "n_pairs": N_PAIRS, "folds": [], "antibiotics": {}}

    for k in selected_folds:
        train_gids = [g for g, f in zip(gids, folds) if f != k]
        test_gids = [g for g, f in zip(gids, folds) if f == k]
        partitions, part_arr = build_fold_reference(k, train_gids, args.ppan_threads)
        n_nodes = len(partitions)
        mmi = WORK / f"fold_{k}" / "node_rep.mmi"

        X = np.zeros((len(gids), n_nodes), dtype=np.uint8)
        for split_name, split_gids in (("train", train_gids), ("test", test_gids)):
            for j, gid in enumerate(split_gids):
                reads = map_isolate(k, gid, n_nodes, mmi, args.map_threads)
                X[gid_index[gid]] = (reads > 0).astype(np.uint8)
                if (j + 1) % 25 == 0:
                    log(f"fold {k} {split_name} evidence {j+1}/{len(split_gids)}")

        ps_mask = np.isin(part_arr, ["persistent", "shell"])
        p_mask = part_arr == "persistent"
        fold_meta = {
            "fold": k, "n_train": len(train_gids), "n_test": len(test_gids),
            "n_nodes": n_nodes,
            "partition_counts": {p: int((part_arr == p).sum()) for p in np.unique(part_arr)},
            "ps_nodes": int(ps_mask.sum()), "p_nodes": int(p_mask.sum()),
        }
        details["folds"].append(fold_meta)

        # Predictions are only final after all folds; save per-fold matrix checkpoint.
        atomic_savez(PRED / f"fold_{k}_features.npz",
                     gids=np.asarray(gids), folds=folds, X=X,
                     ps_mask=ps_mask, p_mask=p_mask, partitions=part_arr)
        log(f"fold {k} modeling checkpoint saved")

    if args.no_aggregate:
        log(f"selected fold workers complete: {selected_folds}; aggregation skipped")
        return

    # Recompute final pooled OOF from saved fold-specific feature matrices.
    missing_features = [
        k for k in range(args.folds)
        if not (PRED / f"fold_{k}_features.npz").exists()
    ]
    if missing_features:
        raise FileNotFoundError(
            "Missing completed feature matrices for folds "
            f"{missing_features}; run those fold workers before aggregation."
        )

    final_rows = []
    for ab_index, ab in enumerate(antibiotics):
        keep_gids, y, fold_vec, groups = [], [], [], []
        fold_rows = {r["genome_id"]: r for r in read_csv(OUT / "global_folds.csv")}
        for gid in gids:
            val = pheno.get(gid, {}).get(ab, "").strip()
            if val in {"0", "1"}:
                keep_gids.append(gid)
                y.append(int(val))
                fold_vec.append(folds[gid_index[gid]])
                groups.append(fold_rows[gid]["st"])
        if len(set(y)) < 2 or sum(y) < 5:
            continue
        y = np.asarray(y)
        fold_vec = np.asarray(fold_vec)
        groups = np.asarray(groups)
        oof_ps = np.zeros(len(y))
        oof_p = np.zeros(len(y))
        for k in range(args.folds):
            d = np.load(PRED / f"fold_{k}_features.npz", allow_pickle=True)
            X = d["X"]
            ps_mask = d["ps_mask"].astype(bool)
            p_mask = d["p_mask"].astype(bool)
            tr = fold_vec != k
            te = fold_vec == k
            if te.sum() == 0 or len(set(y[tr])) < 2:
                continue
            for mask, store in ((ps_mask, oof_ps), (p_mask, oof_p)):
                clf = LogisticRegression(max_iter=2000, class_weight="balanced", C=1.0)
                # Map global gids of this drug subset to this fold feature matrix.
                local_gids = d["gids"].astype(str)
                local_pos = {g: i for i, g in enumerate(local_gids)}
                global_idx = np.asarray([local_pos[g] for g in keep_gids])
                clf.fit(X[global_idx[tr]][:, mask], y[tr])
                store[te] = clf.predict_proba(X[global_idx[te]][:, mask])[:, 1]

        ap_ps = average_precision_score(y, oof_ps)
        ap_p = average_precision_score(y, oof_p)
        boot = cluster_bootstrap_delta(
            y, oof_ps, oof_p, groups, args.n_boot,
            SEED + 90000 + ab_index * 1009
        )
        final_rows.append({
            "antibiotic": ab, "n": len(y), "n_R": int(y.sum()),
            "ap_persistent_shell": ap_ps, "ap_persistent": ap_p,
            "delta_ps_minus_p": ap_ps - ap_p,
            "n_st_groups": int(len(np.unique(groups))), **boot,
        })
        log(f"{ab}: PS={ap_ps:.4f} P={ap_p:.4f} delta={ap_ps-ap_p:+.4f}")

    csv_path = OUT / "p0_12_kp_strict_metrics.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(final_rows[0].keys()))
        w.writeheader()
        w.writerows(final_rows)

    macro = {
        "status": "done",
        "n_antibiotics": len(final_rows),
        "macro_ap_ps": float(np.mean([r["ap_persistent_shell"] for r in final_rows])),
        "macro_ap_persistent": float(np.mean([r["ap_persistent"] for r in final_rows])),
        "macro_delta": float(np.mean([r["delta_ps_minus_p"] for r in final_rows])),
        "note": "Strict fold-specific PPanGGOLiN rebuild; lineage-grouped folds; PS vs persistent comparison.",
        "folds": details["folds"],
    }
    (OUT / "p0_12_kp_strict_summary.json").write_text(
        json.dumps(macro, indent=2), encoding="utf-8"
    )
    log(f"DONE {macro}")


if __name__ == "__main__":
    main()
