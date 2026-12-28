#!/usr/bin/env python3
"""P0-6: repeated same-budget reference-construction resampling.

P0-5 compares different construction budgets selected by one oracle greedy
coverage order.  P0-6 fixes k (default 40) and repeatedly draws uniform
without-replacement subsets from the same 308-genome construction pool, then
rebuilds PPanGGOLiN partitions, representative anchors, minimap2 indexes and
300k-pair read evidence for every replicate.

The unit of resampling here is the construction reference set, not strains or
drugs.  Five replicates are deliberately treated as a small construction
sensitivity panel: their spread is reported as range/SD, not as a precise
bootstrap confidence interval.

Intended for WSL ``panpath-graph``.  Model fitting is performed separately by
``p0_6_train_eval.py`` on Windows.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np

import p0_5_budget_rebuild as p05

ROOT = p05.ROOT
GRAPH_PY = p05.GRAPH_PY
PPANGGOLIN = p05.PPANGGOLIN
MINIMAP2 = p05.MINIMAP2
WGSIM = p05.WGSIM
RAW308 = p05.RAW308
SELECTION = p05.SELECTION
COHORT = p05.COHORT
FULL_FASTA = p05.FULL_FASTA

OUT = ROOT / "data/05_results/wp24_p0_controls/p0_6_reference_resampling"
REP_ROOT = OUT / "replicates"
ANCHOR_ROOT = OUT / "anchors"
EVID_ROOT = OUT / "evidence"
LOG_ROOT = OUT / "logs"
PROGRESS_ROOT = OUT / "progress"
LOCAL = Path(os.environ.get("P06_WORK", "/root/p0_6_resample"))
MMI_ROOT = LOCAL / "mmi"
for d in (REP_ROOT, ANCHOR_ROOT, EVID_ROOT, LOG_ROOT, PROGRESS_ROOT, MMI_ROOT):
    d.mkdir(parents=True, exist_ok=True)

_PRINT_LOCK = threading.Lock()
_PROGRESS_LOCK = threading.Lock()
DESIGN_PATH = OUT / "p0_6_design.json"


def log(msg: str, rid: str | None = None) -> None:
    ts = time.strftime("%Y-%m-%d %H:%M:%S")
    line = f"{ts} [{rid}] {msg}" if rid else f"{ts} {msg}"
    with _PRINT_LOCK:
        print(line, flush=True)
    logfile = LOG_ROOT / (f"{rid}.log" if rid else "orchestrator.log")
    with logfile.open("a", encoding="utf-8") as fh:
        fh.write(line + "\n")


def atomic_json(path: Path, obj: dict) -> None:
    p05.atomic_json(path, obj)


def greedy_order() -> list[str]:
    return p05.greedy_order()


def make_design(k: int, n_replicates: int, seed: int, force: bool = False) -> dict:
    if DESIGN_PATH.exists() and not force:
        design = json.loads(DESIGN_PATH.read_text(encoding="utf-8"))
        if int(design["k"]) != k or int(design["n_replicates"]) != n_replicates:
            raise ValueError(
                f"existing design {DESIGN_PATH} has k={design['k']}, "
                f"n={design['n_replicates']}; use --force-design only if you "
                "intend to invalidate old replicate directories."
            )
        return design

    pool = greedy_order()
    if not 1 <= k <= len(pool):
        raise ValueError(f"k must be in [1,{len(pool)}], got {k}")

    greedy_k = pool[:k]
    replicates = {}
    overlaps = []
    for i in range(n_replicates):
        rid = f"r{i + 1:02d}"
        rng = np.random.default_rng(seed + 1000 * k + i)
        ix = rng.choice(len(pool), size=k, replace=False)
        genomes = [pool[int(j)] for j in ix]
        replicates[rid] = {
            "seed": int(seed + 1000 * k + i),
            "genomes": genomes,
            "overlap_with_greedy_k": int(len(set(genomes) & set(greedy_k))),
        }
        overlaps.append(replicates[rid]["overlap_with_greedy_k"])

    design = {
        "status": "designed",
        "k": k,
        "n_replicates": n_replicates,
        "base_seed": seed,
        "sampling": "uniform_without_replacement_from_308_greedy_construction_pool",
        "note": (
            "The 308 construction accessions do not have a joined ST label in "
            "full_mlst.csv (whose keys are BV-BRC numeric genome IDs); therefore "
            "this is uniform reference-set resampling, not ST-stratified "
            "sampling. Overlap with the oracle greedy first-k set is recorded."
        ),
        "greedy_k_genomes": greedy_k,
        "replicates": replicates,
        "greedy_overlap_summary": {
            "min": int(min(overlaps)),
            "median": float(np.median(overlaps)),
            "max": int(max(overlaps)),
            "mean": float(np.mean(overlaps)),
        },
        "created_at": time.strftime("%Y-%m-%d %H:%M:%S"),
    }
    atomic_json(DESIGN_PATH, design)
    return design


def write_lists(rid: str, genomes: list[str]) -> tuple[Path, Path, Path]:
    work = LOCAL / rid
    input_dir = work / "fasta_named"
    input_dir.mkdir(parents=True, exist_ok=True)
    fasta_list = work / "fasta_list.tsv"
    gff_list = work / "gff_list.tsv"

    fa_rows, gff_rows = [], []
    for acc in genomes:
        src_fa = RAW308 / acc / f"{acc}_genomic.fna"
        src_gff = RAW308 / acc / f"{acc}_genomic.gff"
        if not src_fa.exists() or not src_gff.exists():
            raise FileNotFoundError(f"missing decompressed input for {acc}: {src_fa}, {src_gff}")
        named_fa = input_dir / f"{acc}.fasta"
        if not named_fa.exists():
            named_fa.symlink_to(src_fa)
        fa_rows.append((acc, str(src_fa)))
        gff_rows.append((acc, str(src_gff)))

    fasta_list.write_text("".join(f"{a}\t{p}\n" for a, p in fa_rows), encoding="utf-8")
    gff_list.write_text("".join(f"{a}\t{p}\n" for a, p in gff_rows), encoding="utf-8")
    return fasta_list, gff_list, input_dir


def partition_counts(anchor_dir: Path) -> dict[str, int]:
    mapping = anchor_dir / "anchor_mapping.csv.gz"
    if not mapping.exists():
        return {}
    counts: dict[str, set[int]] = {}
    with gzip.open(mapping, "rt") as fh:
        for row in csv.DictReader(fh):
            counts.setdefault(row["partition"], set()).add(int(row["node"]))
    return {p: len(nodes) for p, nodes in sorted(counts.items())}


def build_reference(rid: str, genomes: list[str], cpu: int, force: bool = False) -> dict:
    fasta_list, gff_list, fasta_dir = write_lists(rid, genomes)
    work = LOCAL / rid
    run_dir = work / "ppanggolin_run"
    h5 = run_dir / "pangenome.h5"
    table_dir = run_dir / "table"
    anchor_dir = ANCHOR_ROOT / rid
    node_fasta = anchor_dir / "node_rep.fasta"
    family_json = anchor_dir / "family_to_node.json"
    mmi = MMI_ROOT / f"{rid}.mmi"

    if force and run_dir.exists():
        shutil.rmtree(run_dir)
    if not h5.exists():
        log(f"running PPanGGOLiN for {len(genomes)} genomes", rid)
        p05.run_cmd([
            PPANGGOLIN, "workflow",
            "--anno", str(gff_list),
            "--fasta", str(fasta_list),
            "--output", str(run_dir),
            "--cpu", str(cpu),
            "--force",
        ], LOG_ROOT / f"ppanggolin_{rid}.log")
    else:
        log("pangenome.h5 exists; skip clustering", rid)

    if not table_dir.exists() or not any(table_dir.glob("*.tsv")):
        log("exporting per-genome family tables", rid)
        p05.run_cmd([
            PPANGGOLIN, "write_genomes",
            "-p", str(h5), "-o", str(run_dir),
            "--table", "--cpu", str(cpu), "-f",
        ], LOG_ROOT / f"write_genomes_{rid}.log")

    if not node_fasta.exists() or not family_json.exists():
        log("extracting representative CDS and node mapping", rid)
        helper = ROOT / "src/scripts/build_sa_anchor_perfold.py"
        p05.run_cmd([
            GRAPH_PY, str(helper), str(run_dir), str(fasta_dir), str(anchor_dir)
        ], LOG_ROOT / f"anchor_extract_{rid}.log")
    else:
        log("anchor representatives exist; skip extraction", rid)

    n_nodes = len(json.loads(family_json.read_text(encoding="utf-8")))
    if not mmi.exists():
        log(f"building minimap2 index for {n_nodes} families", rid)
        p05.run_cmd([MINIMAP2, "-d", str(mmi), str(node_fasta)],
                    LOG_ROOT / f"minimap_index_{rid}.log")
    else:
        log("minimap2 index exists", rid)

    info = {
        "reference_id": rid,
        "k": len(genomes),
        "n_construction_genomes": len(genomes),
        "n_family_nodes": n_nodes,
        "partition_counts": partition_counts(anchor_dir),
        "genomes": genomes,
        "ppanggolin_run": str(run_dir),
        "anchor_dir": str(anchor_dir),
        "mmi": str(mmi),
        "built_at": time.strftime("%Y-%m-%d %H:%M:%S"),
    }
    atomic_json(REP_ROOT / f"reference_{rid}.json", info)
    log(f"done: {n_nodes} family nodes; partitions={info['partition_counts']}", rid)
    return info


def read_gids(limit: int | None = None) -> list[str]:
    return p05.read_gids(limit=limit)


def valid_evidence(path: Path, npairs: int) -> bool:
    if not path.exists():
        return False
    try:
        with np.load(path, allow_pickle=True) as d:
            return int(d["target_pairs"]) == npairs and int(d["g_reads"].sum()) > 0
    except Exception:
        return False


def map_one_gid(gid: str, refs: dict[str, dict], npairs: int,
                threads: int, keep_work: bool = False) -> dict:
    started = time.time()
    fasta = FULL_FASTA / f"{gid}.fasta"
    if not fasta.exists():
        return {"isolate": gid, "status": "missing_fasta", "reference_errors": {}}

    pending = []
    existing = {}
    for rid, ref in refs.items():
        out = EVID_ROOT / rid / f"{gid}.npz"
        if valid_evidence(out, npairs):
            existing[rid] = "skipped"
        else:
            pending.append(rid)

    if not pending:
        return {"isolate": gid, "status": "skipped", "assigned": {},
                "reference_errors": {}}

    work = LOCAL / "mapping_work" / gid
    work.mkdir(parents=True, exist_ok=True)
    r1 = work / "R1.fastq"
    try:
        if not r1.exists() or r1.stat().st_size == 0:
            seed = p05.deterministic_seed(gid)
            wg = subprocess.run([
                WGSIM, "-e", "0.01", "-d", "350", "-1", "150", "-2", "150",
                "-N", str(npairs), "-S", str(seed),
                str(fasta), str(r1), "/dev/null",
            ], capture_output=True, text=True)
            if wg.returncode != 0 or not r1.exists():
                return {"isolate": gid, "status": "wgsim_failed",
                        "error": wg.stderr[-500:], "reference_errors": {}}

        assigned: dict[str, int] = {}
        errors: dict[str, str] = {}
        for rid in pending:
            ref = refs[rid]
            n_nodes = int(ref["n_family_nodes"])
            paf = work / f"{rid}.paf"
            with paf.open("w") as pf:
                mp = subprocess.run([
                    MINIMAP2, "-t", str(threads), "-N", "30",
                    "--secondary=yes", str(ref["mmi"]), str(r1)
                ], stdout=pf, stderr=subprocess.PIPE, text=True)
            if mp.returncode != 0:
                errors[rid] = "minimap_failed: " + mp.stderr[-300:]
                continue

            reads, ident, n_assigned = p05.parse_paf_best(paf, n_nodes)
            if n_assigned <= 0:
                errors[rid] = "zero_evidence"
                continue

            out_dir = EVID_ROOT / rid
            out_dir.mkdir(parents=True, exist_ok=True)
            final = out_dir / f"{gid}.npz"
            tmp = out_dir / f"{gid}.tmp.npz"
            np.savez_compressed(
                tmp,
                g_reads=reads,
                g_ident=ident,
                target_pairs=npairs,
                wgsim_seed=p05.deterministic_seed(gid),
                assigned_reads=n_assigned,
                reference_id=rid,
                k=int(ref["k"]),
            )
            os.replace(tmp, final)
            assigned[rid] = n_assigned

        if assigned and not errors:
            status = "ok"
        elif assigned and errors:
            status = "partial_error"
        else:
            status = "error"
        return {
            "isolate": gid,
            "status": status,
            "assigned": assigned,
            "reference_errors": errors,
            "seconds": round(time.time() - started, 2),
        }
    except Exception as exc:
        return {"isolate": gid, "status": "error",
                "error_type": type(exc).__name__, "error": str(exc)[-500:],
                "reference_errors": {}}
    finally:
        if not keep_work:
            shutil.rmtree(work, ignore_errors=True)


def run_mapping(rids: list[str], workers: int, threads: int, npairs: int,
                limit: int | None) -> None:
    refs = {}
    for rid in rids:
        info_path = REP_ROOT / f"reference_{rid}.json"
        if not info_path.exists():
            raise FileNotFoundError(f"missing {info_path}; build references first")
        refs[rid] = json.loads(info_path.read_text(encoding="utf-8"))

    gids = read_gids(limit)
    tag = "_".join(rids)
    progress_path = PROGRESS_ROOT / f"mapping_{tag}.json"
    state = {
        "status": "running",
        "reference_ids": rids,
        "npairs": npairs,
        "total": len(gids),
        "completed": 0,
        "skipped": 0,
        "partial_error": 0,
        "errors": 0,
        "results": [],
        "started_at": time.strftime("%Y-%m-%d %H:%M:%S"),
    }
    if progress_path.exists():
        try:
            old = json.loads(progress_path.read_text(encoding="utf-8"))
            if old.get("reference_ids") == rids and old.get("npairs") == npairs:
                for key in ("completed", "skipped", "partial_error", "errors", "results"):
                    if key in old:
                        state[key] = old[key]
        except Exception:
            pass

    # Only fully successful/skipped isolates are removed from the pending set.
    # partial_error/error isolates are retried; completed NPZs are individually
    # skipped by map_one_gid.
    done_gids = {
        r["isolate"] for r in state["results"]
        if r.get("status") in {"ok", "skipped"}
    }
    pending_gids = [g for g in gids if g not in done_gids]
    log(f"mapping {len(pending_gids)} pending isolates across {rids} "
        f"with {workers}x{threads} threads")

    t0 = time.time()
    since_save = 0
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futs = {
            pool.submit(map_one_gid, gid, refs, npairs, threads): gid
            for gid in pending_gids
        }
        for i, fut in enumerate(as_completed(futs), 1):
            res = fut.result()
            with _PROGRESS_LOCK:
                state["results"].append(res)
                if res["status"] == "skipped":
                    state["skipped"] += 1
                elif res["status"] == "ok":
                    state["completed"] += 1
                elif res["status"] == "partial_error":
                    state["partial_error"] += 1
                else:
                    state["errors"] += 1
                since_save += 1
                if since_save >= 10 or i == len(pending_gids):
                    state["elapsed_seconds"] = round(time.time() - t0, 1)
                    state["updated_at"] = time.strftime("%Y-%m-%d %H:%M:%S")
                    atomic_json(progress_path, state)
                    since_save = 0
            if i % 25 == 0 or i == len(pending_gids):
                log(f"{i}/{len(pending_gids)} this session; ok={state['completed']} "
                    f"skip={state['skipped']} partial={state['partial_error']} "
                    f"err={state['errors']}", ",".join(rids))

    bad = [r for r in state["results"]
           if r.get("status") not in {"ok", "skipped"}]
    if bad:
        atomic_json(PROGRESS_ROOT / f"mapping_errors_{tag}.json", {"errors": bad})
    state["status"] = "complete_with_errors" if bad else "complete"
    state["finished_at"] = time.strftime("%Y-%m-%d %H:%M:%S")
    atomic_json(progress_path, state)
    log(f"mapping finished: {state['completed']} new ok, {state['skipped']} skipped, "
        f"{state['partial_error']} partial, {state['errors']} errors")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--k", type=int, default=40)
    ap.add_argument("--n-replicates", type=int, default=5)
    ap.add_argument("--base-seed", type=int, default=20261226)
    ap.add_argument("--rids", nargs="*", help="subset of replicate IDs, e.g. r01 r03")
    ap.add_argument("--cpu", type=int, default=8)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--npairs", type=int, default=300_000)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--build-only", action="store_true")
    ap.add_argument("--map-only", action="store_true")
    ap.add_argument("--force-build", action="store_true")
    ap.add_argument("--force-design", action="store_true")
    args = ap.parse_args()

    design = make_design(args.k, args.n_replicates, args.base_seed, args.force_design)
    all_rids = sorted(design["replicates"])
    rids = args.rids or all_rids
    unknown = sorted(set(rids) - set(all_rids))
    if unknown:
        raise ValueError(f"unknown replicate IDs: {unknown}; available={all_rids}")

    if not args.map_only:
        for rid in rids:
            build_reference(
                rid, design["replicates"][rid]["genomes"],
                args.cpu, force=args.force_build,
            )

    if not args.build_only:
        run_mapping(rids, args.workers, args.threads, args.npairs, args.limit)


if __name__ == "__main__":
    main()
