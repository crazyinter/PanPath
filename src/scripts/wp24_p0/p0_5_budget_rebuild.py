#!/usr/bin/env python3
"""P0-5: truly rebuild E. coli reference libraries at construction budgets.

For each budget k, the first k genomes in the precomputed greedy-coverage order
are used to run PPanGGOLiN clustering/partitioning.  A representative CDS is
chosen for every resulting family, a minimap2 index is built, and every
evaluation isolate is re-simulated to 300,000 read pairs and mapped to that
new index.  Evidence NPZs are written per (k, isolate), so interruption resumes
at the isolate level.

This script is intended for the WSL ``panpath-graph`` environment (stdlib +
numpy only).  Model fitting is performed separately on Windows by
``p0_5_train_eval.py``.
"""
from __future__ import annotations

import argparse
import csv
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

BIN_DIR = os.environ.get("PANPATH_GRAPH_BIN", "/root/miniforge3/envs/panpath-graph/bin")
os.environ["PATH"] = BIN_DIR + ":" + os.environ.get("PATH", "")

ROOT = Path(
    os.environ.get("PANPATH_ROOT")
    or Path(__file__).resolve().parents[3]
).expanduser().resolve()
LOCAL = Path(os.environ.get("P05_WORK", "/root/p0_5_budget"))
GRAPH_PY = os.environ.get("PANPATH_GRAPH_PY", str(Path(BIN_DIR) / "python"))
PPANGGOLIN = os.environ.get("PANPATH_PPANGGOLIN", str(Path(BIN_DIR) / "ppanggolin"))
MINIMAP2 = os.environ.get("PANPATH_MINIMAP2", str(Path(BIN_DIR) / "minimap2"))
WGSIM = shutil.which("wgsim") or "/usr/bin/wgsim"
RAW308 = Path(os.environ.get("P05_RAW308", "/root/panpath308/input"))

SELECTION = (ROOT / "data/05_results/wp23_selection/s5_selection.json")
COHORT = ROOT / "data/04_external/bvbrc/full_cohort.csv"
FULL_FASTA = ROOT / "data/04_external/full_fasta"
OUT = ROOT / "data/05_results/wp24_p0_controls/p0_5_budget_rebuild"
ANCHOR_ROOT = OUT / "anchors"
EVID_ROOT = OUT / "evidence"
LOG_ROOT = OUT / "logs"
PROGRESS_ROOT = OUT / "progress"
for d in (ANCHOR_ROOT, EVID_ROOT, LOG_ROOT, PROGRESS_ROOT):
    d.mkdir(parents=True, exist_ok=True)

_PRINT_LOCK = threading.Lock()
_PROGRESS_LOCK = threading.Lock()


def log(msg: str, k: int | None = None) -> None:
    ts = time.strftime("%Y-%m-%d %H:%M:%S")
    line = f"{ts} [k={k}] {msg}" if k is not None else f"{ts} {msg}"
    with _PRINT_LOCK:
        print(line, flush=True)
    logfile = LOG_ROOT / (f"build_k{k}.log" if k is not None else "orchestrator.log")
    with logfile.open("a", encoding="utf-8") as fh:
        fh.write(line + "\n")


def atomic_json(path: Path, obj: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, indent=2, ensure_ascii=False), encoding="utf-8")
    os.replace(tmp, path)


def run_cmd(cmd: list[str], log_path: Path, cwd: Path | None = None) -> None:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open("a", encoding="utf-8") as lf:
        lf.write("\n$ " + " ".join(cmd) + "\n")
        lf.flush()
        proc = subprocess.run(cmd, cwd=str(cwd) if cwd else None,
                             stdout=lf, stderr=subprocess.STDOUT)
    if proc.returncode != 0:
        raise RuntimeError(f"command failed ({proc.returncode}); see {log_path}: {' '.join(cmd)}")


def greedy_order() -> list[str]:
    data = json.loads(SELECTION.read_text(encoding="utf-8"))
    order = data.get("greedy_genome_order")
    if not order or len(order) != 308:
        raise RuntimeError(f"expected 308 greedy genomes in {SELECTION}")
    return order


def write_lists(k: int, genomes: list[str]) -> tuple[Path, Path, Path]:
    work = LOCAL / f"k{k}"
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


def build_reference(k: int, cpu: int, force: bool = False) -> dict:
    genomes = greedy_order()[:k]
    fasta_list, gff_list, fasta_dir = write_lists(k, genomes)
    run_dir = LOCAL / f"k{k}" / "ppanggolin_run"
    h5 = run_dir / "pangenome.h5"
    table_dir = run_dir / "table"
    anchor_dir = ANCHOR_ROOT / f"k{k}"
    node_fasta = anchor_dir / "node_rep.fasta"
    family_json = anchor_dir / "family_to_node.json"
    mmi = LOCAL / "mmi" / f"k{k}.mmi"
    mmi.parent.mkdir(parents=True, exist_ok=True)

    if force and run_dir.exists():
        shutil.rmtree(run_dir)
    if not h5.exists():
        log(f"running PPanGGOLiN workflow for {k} genomes", k)
        run_cmd([
            PPANGGOLIN, "workflow",
            "--anno", str(gff_list),
            "--fasta", str(fasta_list),
            "--output", str(run_dir),
            "--cpu", str(cpu),
            "--force",
        ], LOG_ROOT / f"ppanggolin_k{k}.log")
    else:
        log("pangenome.h5 exists; skip clustering", k)

    if not table_dir.exists() or not any(table_dir.glob("*.tsv")):
        log("exporting per-genome family tables", k)
        run_cmd([
            PPANGGOLIN, "write_genomes",
            "-p", str(h5), "-o", str(run_dir),
            "--table", "--cpu", str(cpu), "-f",
        ], LOG_ROOT / f"write_genomes_k{k}.log")

    if not node_fasta.exists() or not family_json.exists():
        log("extracting representative CDS and node mapping", k)
        helper = ROOT / "src/scripts/build_sa_anchor_perfold.py"
        run_cmd([
            GRAPH_PY, str(helper), str(run_dir), str(fasta_dir), str(anchor_dir)
        ], LOG_ROOT / f"anchor_extract_k{k}.log")
    else:
        log("anchor representatives exist; skip extraction", k)

    n_nodes = len(json.loads(family_json.read_text(encoding="utf-8")))
    if not mmi.exists():
        log(f"building minimap2 index for {n_nodes} families", k)
        run_cmd([MINIMAP2, "-d", str(mmi), str(node_fasta)],
                LOG_ROOT / f"minimap_index_k{k}.log")
    else:
        log("minimap2 index exists", k)

    info = {
        "k": k,
        "n_construction_genomes": k,
        "n_family_nodes": n_nodes,
        "genomes": genomes,
        "ppanggolin_run": str(run_dir),
        "anchor_dir": str(anchor_dir),
        "mmi": str(mmi),
        "built_at": time.strftime("%Y-%m-%d %H:%M:%S"),
    }
    atomic_json(OUT / f"reference_k{k}.json", info)
    return info


def read_gids(limit: int | None = None, only: list[str] | None = None) -> list[str]:
    with COHORT.open(encoding="utf-8") as fh:
        gids = [r["genome_id"] for r in csv.DictReader(fh)]
    if only:
        wanted = set(only)
        gids = [g for g in gids if g in wanted]
    if limit:
        gids = gids[:limit]
    return gids


def parse_paf_best(paf_path: Path, n_nodes: int) -> tuple[np.ndarray, np.ndarray, int]:
    best_match = {}
    best_block = {}
    with paf_path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 11 or not p[5].startswith("node_"):
                continue
            q = p[0]
            try:
                node = int(p[5][5:])
                matches = int(p[9])
                blocklen = int(p[10])
            except ValueError:
                continue
            old = best_match.get(q, -1)
            if matches > old:
                best_match[q] = matches
                best_block[q] = (node, matches, blocklen)

    reads = np.zeros(n_nodes, dtype=np.int32)
    ident_sum = np.zeros(n_nodes, dtype=np.float64)
    for node, matches, blocklen in best_block.values():
        if 0 <= node < n_nodes:
            reads[node] += 1
            ident_sum[node] += matches / max(blocklen, 1)
    ident = np.zeros(n_nodes, dtype=np.float32)
    hit = reads > 0
    ident[hit] = (ident_sum[hit] / reads[hit]).astype(np.float32)
    return reads, ident, int(reads.sum())


def deterministic_seed(gid: str) -> int:
    return int(hashlib.sha256(gid.encode()).hexdigest()[:8], 16) % 2_000_000_000


def map_one(gid: str, refs: dict[int, dict], npairs: int,
            threads: int, keep_work: bool = False) -> dict:
    started = time.time()
    fasta = FULL_FASTA / f"{gid}.fasta"
    if not fasta.exists():
        return {"isolate": gid, "status": "missing_fasta"}

    pending = []
    for k, ref in refs.items():
        out = EVID_ROOT / f"k{k}" / f"{gid}.npz"
        valid = False
        if out.exists():
            try:
                with np.load(out, allow_pickle=True) as d:
                    valid = int(d["target_pairs"]) == npairs and int(d["g_reads"].sum()) > 0
            except Exception:
                valid = False
        if not valid:
            pending.append(k)
    if not pending:
        return {"isolate": gid, "status": "skipped"}

    work = LOCAL / "mapping_work" / gid
    work.mkdir(parents=True, exist_ok=True)
    r1 = work / "R1.fastq"
    try:
        if not r1.exists() or r1.stat().st_size == 0:
            seed = deterministic_seed(gid)
            wg = subprocess.run([
                WGSIM, "-e", "0.01", "-d", "350", "-1", "150", "-2", "150",
                "-N", str(npairs), "-S", str(seed),
                str(fasta), str(r1), "/dev/null",
            ], capture_output=True, text=True)
            if wg.returncode != 0 or not r1.exists():
                return {"isolate": gid, "status": "wgsim_failed",
                        "error": wg.stderr[-500:]}

        results = {}
        for k in pending:
            ref = refs[k]
            n_nodes = int(ref["n_family_nodes"])
            paf = work / f"k{k}.paf"
            with paf.open("w") as pf:
                mp = subprocess.run([
                    MINIMAP2, "-t", str(threads), "-N", "30",
                    "--secondary=yes", str(ref["mmi"]), str(r1)
                ], stdout=pf, stderr=subprocess.PIPE, text=True)
            if mp.returncode != 0:
                return {"isolate": gid, "status": "minimap_failed", "k": k,
                        "error": mp.stderr[-500:]}
            reads, ident, assigned = parse_paf_best(paf, n_nodes)
            if assigned <= 0:
                return {"isolate": gid, "status": "zero_evidence", "k": k}

            out_dir = EVID_ROOT / f"k{k}"
            out_dir.mkdir(parents=True, exist_ok=True)
            final = out_dir / f"{gid}.npz"
            tmp = out_dir / f"{gid}.tmp.npz"
            np.savez_compressed(
                tmp,
                g_reads=reads,
                g_ident=ident,
                target_pairs=npairs,
                wgsim_seed=deterministic_seed(gid),
                assigned_reads=assigned,
                k=k,
            )
            os.replace(tmp, final)
            results[str(k)] = assigned
        return {"isolate": gid, "status": "ok", "assigned": results,
                "seconds": round(time.time() - started, 2)}
    except Exception as exc:
        return {"isolate": gid, "status": "error",
                "error_type": type(exc).__name__, "error": str(exc)[-500:]}
    finally:
        if not keep_work:
            shutil.rmtree(work, ignore_errors=True)


def run_mapping(ks: list[int], workers: int, threads: int, npairs: int,
                limit: int | None, only: list[str] | None) -> None:
    refs = {}
    for k in ks:
        info_path = OUT / f"reference_k{k}.json"
        if not info_path.exists():
            raise FileNotFoundError(f"missing {info_path}; build references first")
        refs[k] = json.loads(info_path.read_text(encoding="utf-8"))

    gids = read_gids(limit, only)
    progress_path = PROGRESS_ROOT / f"mapping_{'_'.join(map(str, ks))}.json"
    state = {
        "status": "running", "ks": ks, "total": len(gids),
        "completed": 0, "skipped": 0, "errors": 0, "results": [],
        "started_at": time.strftime("%Y-%m-%d %H:%M:%S"),
    }
    if progress_path.exists():
        try:
            old = json.loads(progress_path.read_text(encoding="utf-8"))
            if old.get("ks") == ks:
                state.update({kk: old[kk] for kk in
                              ("completed", "skipped", "errors", "results") if kk in old})
        except Exception:
            pass

    done_gids = {r["isolate"] for r in state["results"]
                 if r.get("status") in {"ok", "skipped"}}
    pending_gids = [g for g in gids if g not in done_gids]
    log(f"mapping {len(pending_gids)} pending isolates with {workers} workers x {threads} threads")

    t0 = time.time()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futs = {pool.submit(map_one, g, refs, npairs, threads): g for g in pending_gids}
        since_save = 0
        for i, fut in enumerate(as_completed(futs), 1):
            res = fut.result()
            with _PROGRESS_LOCK:
                state["results"].append(res)
                if res["status"] == "skipped":
                    state["skipped"] += 1
                elif res["status"] in {"ok"}:
                    state["completed"] += 1
                else:
                    state["errors"] += 1
                since_save += 1
                if since_save >= 10 or i == len(pending_gids):
                    state["elapsed_seconds"] = round(time.time() - t0, 1)
                    state["updated_at"] = time.strftime("%Y-%m-%d %H:%M:%S")
                    atomic_json(progress_path, state)
                    since_save = 0
            if i % 25 == 0 or i == len(pending_gids):
                log(f"{i}/{len(pending_gids)} this session; "
                    f"ok={state['completed']} skip={state['skipped']} "
                    f"err={state['errors']}", ks[0] if len(ks) == 1 else None)

    errors = [r for r in state["results"] if r.get("status") not in {"ok", "skipped"}]
    if errors:
        atomic_json(PROGRESS_ROOT / f"mapping_errors_{'_'.join(map(str, ks))}.json",
                    {"errors": errors})
    state["status"] = "complete_with_errors" if errors else "complete"
    state["finished_at"] = time.strftime("%Y-%m-%d %H:%M:%S")
    atomic_json(progress_path, state)
    log(f"mapping finished: {state['completed']} new, {state['skipped']} skipped, "
        f"{state['errors']} errors")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ks", type=int, nargs="+", default=[40])
    ap.add_argument("--cpu", type=int, default=8, help="PPanGGOLiN CPUs")
    ap.add_argument("--workers", type=int, default=6, help="parallel isolate workers")
    ap.add_argument("--threads", type=int, default=2, help="minimap2 threads per worker")
    ap.add_argument("--npairs", type=int, default=300_000)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--gids", nargs="*")
    ap.add_argument("--build-only", action="store_true")
    ap.add_argument("--map-only", action="store_true")
    ap.add_argument("--force-build", action="store_true")
    args = ap.parse_args()

    if not args.map_only:
        for k in args.ks:
            build_reference(k, args.cpu, force=args.force_build)
    if not args.build_only:
        run_mapping(args.ks, args.workers, args.threads, args.npairs,
                    args.limit, args.gids)


if __name__ == "__main__":
    main()
