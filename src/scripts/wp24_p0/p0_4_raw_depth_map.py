#!/usr/bin/env python3
"""P0-4 exact depth-matching branch: downsample real paired FASTQ and remap.

Run inside WSL because minimap2 and the PanPath graph indexes live there:

    wsl -e bash -lc '
      cd "$PANPATH_ROOT" &&
      PANPATH_WORK=/root \
      python src/scripts/wp24_p0/p0_4_raw_depth_map.py --workers 4
    '

Each isolate is an independent checkpoint.  The script performs deterministic
paired-reservoir sampling to exactly ``--target-pairs`` read pairs, runs the same
graph/linear minimap2 anchoring procedure as ``anchor_real_reads.py``, and writes
``real_depth_evidence_300k/<isolate>.npz``.  Source FASTQ files are never
modified or deleted.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import random
import subprocess
import time
import zlib
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

ROOT = Path(
    os.environ.get("PANPATH_ROOT")
    or Path(__file__).resolve().parents[3]
).expanduser().resolve()
WORK = Path(os.environ.get("PANPATH_WORK", "/root"))
LIV = ROOT / "data" / "06_external" / "liverpool"
FASTQ_DIR = LIV / "real_reads" / "fastq"
FASTQ_ROOTS = [FASTQ_DIR]
_extra_fastq_roots = os.environ.get("P0_4_FASTQ_ROOTS", "")
if _extra_fastq_roots:
    FASTQ_ROOTS = [Path(x) for x in _extra_fastq_roots.split(os.pathsep) if x] + FASTQ_ROOTS
OUT_DIR = LIV / "real_depth_evidence_300k"
LOCAL_WORK = WORK / "p0_4_depth_work"
MM = os.environ.get(
    "PANPATH_MINIMAP2",
    "/root/miniforge3/envs/panpath-graph/bin/minimap2",
)
G_MMI = WORK / "panpath_anchor" / "node_rep.mmi"
L_MMI = WORK / "panpath_anchor" / "mg1655.mmi"
MG_MAP = WORK / "panpath_anchor" / "linear" / "mg_mapping.json"
P0_OUT = ROOT / "data" / "05_results" / "wp24_p0_controls" / "p0_4_real_depth"
PROGRESS = P0_OUT / "raw_mapping_progress.json"
FAILURES = P0_OUT / "raw_mapping_failures.json"
N_NODES = 22319
ALLOW_CORRUPT_PREFIX = os.environ.get("P0_4_ALLOW_CORRUPT_PREFIX", "0") == "1"

_MG_TO_NODE = None


def atomic_json(path: Path, obj: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, indent=2, ensure_ascii=False), encoding="utf-8")
    tmp.replace(path)


def paired_fastqs(isolate_dir: Path) -> tuple[Path, Path] | None:
    r1s = sorted(isolate_dir.glob("*_1.fastq.gz"))
    if not r1s:
        return None
    r1 = r1s[0]
    r2_name = r1.name.replace("_1.fastq.gz", "_2.fastq.gz")
    r2 = r1.with_name(r2_name)
    if not r2.exists():
        candidates = sorted(isolate_dir.glob("*_2.fastq.gz"))
        if not candidates:
            return None
        r2 = candidates[0]
    if any(Path(str(p) + ".aria2").exists() for p in (r1, r2)):
        return None
    return r1, r2


def resolve_fastqs(isolate: str) -> tuple[Path, Path] | None:
    """Find a complete pair across G-drive and archive/scratch roots."""
    fallback: Path | None = None
    for root in FASTQ_ROOTS:
        idir = root / isolate
        if not idir.exists():
            continue
        fallback = idir
        fqs = paired_fastqs(idir)
        if fqs is not None:
            return fqs
    if fallback is not None:
        return paired_fastqs(fallback)
    return None


def reservoir_downsample(r1: Path, r2: Path, out1: Path, out2: Path,
                         target_pairs: int, seed: int) -> tuple[int, str | None]:
    """Exact paired reservoir sample; returns source pairs and optional warning."""
    rng = random.Random(seed)
    reservoir: list[tuple[bytes, bytes]] = []
    source_pairs = 0
    warning: str | None = None

    try:
        with gzip.open(r1, "rb") as f1, gzip.open(r2, "rb") as f2:
            while True:
                b1 = [f1.readline() for _ in range(4)]
                if not b1[0]:
                    break
                b2 = [f2.readline() for _ in range(4)]
                if not b2[0] or not b2[3]:
                    raise ValueError(f"truncated paired FASTQ at pair {source_pairs}")
                item = (b"".join(b1), b"".join(b2))
                if source_pairs < target_pairs:
                    reservoir.append(item)
                else:
                    j = rng.randrange(source_pairs + 1)
                    if j < target_pairs:
                        reservoir[j] = item
                source_pairs += 1
    except (EOFError, gzip.BadGzipFile, zlib.error, OSError) as exc:
        if not ALLOW_CORRUPT_PREFIX:
            raise
        warning = (
            f"accepted readable prefix after {source_pairs} complete pairs; "
            f"{type(exc).__name__}: {str(exc)[-200:]}"
        )
        print(f"[corrupt-prefix] {r1.name}: {warning}", flush=True)

    if source_pairs < target_pairs:
        raise ValueError(
            f"only {source_pairs} pairs available (< {target_pairs}); "
            "refusing to upsample"
        )

    out1.parent.mkdir(parents=True, exist_ok=True)
    with open(out1, "wb") as w1, open(out2, "wb") as w2:
        for block1, block2 in reservoir:
            w1.write(block1)
            w2.write(block2)
    return source_pairs, warning


def parse_paf_stream(process: subprocess.Popen, linear: bool) -> tuple[np.ndarray, np.ndarray]:
    global _MG_TO_NODE
    if linear and _MG_TO_NODE is None:
        _MG_TO_NODE = json.loads(MG_MAP.read_text())["mg_to_node"]

    best: dict[str, tuple[str, int, int]] = {}
    assert process.stdout is not None
    for line in process.stdout:
        p = line.rstrip("\n").split("\t")
        if len(p) < 11:
            continue
        qname, target = p[0], p[5]
        try:
            matches, blocklen = int(p[9]), int(p[10])
        except ValueError:
            continue
        old = best.get(qname)
        if old is None or matches > old[1]:
            best[qname] = (target, matches, blocklen)

    reads = np.zeros(N_NODES, dtype=np.int32)
    ident_sum = np.zeros(N_NODES, dtype=np.float64)
    for target, matches, blocklen in best.values():
        if linear:
            info = _MG_TO_NODE.get(target)
            if info is None:
                continue
            node = int(info["node"])
        else:
            if not target.startswith("node_"):
                continue
            node = int(target.split("_", 1)[1])
        if node < 0 or node >= N_NODES:
            continue
        reads[node] += 1
        ident_sum[node] += matches / max(blocklen, 1)

    ident = np.zeros(N_NODES, dtype=np.float32)
    mask = reads > 0
    ident[mask] = (ident_sum[mask] / reads[mask]).astype(np.float32)
    return reads, ident


def run_minimap(mmi: Path, fq1: Path, fq2: Path, threads: int,
                linear: bool) -> tuple[np.ndarray, np.ndarray]:
    cmd = [
        MM, "-t", str(threads), "-N", "30", "--secondary=yes",
        str(mmi), str(fq1), str(fq2),
    ]
    proc = subprocess.Popen(
        cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        text=True, bufsize=1,
    )
    try:
        reads, ident = parse_paf_stream(proc, linear)
        _, stderr = proc.communicate(timeout=3600)
    except Exception:
        proc.kill()
        proc.wait()
        raise
    if proc.returncode != 0:
        raise RuntimeError(f"minimap2 failed ({proc.returncode}): {stderr[-1000:]}")
    return reads, ident


def _process_isolate_unsafe(isolate: str, target_pairs: int, threads: int,
                            seed: int, keep_work: bool) -> dict:
    out_npz = OUT_DIR / f"{isolate}.npz"
    if out_npz.exists():
        try:
            d = np.load(out_npz)
            if "g_reads" in d and int(d["target_pairs"]) == target_pairs:
                return {"isolate": isolate, "status": "skipped"}
        except Exception:
            pass

    fqs = resolve_fastqs(isolate)
    if fqs is None:
        return {"isolate": isolate, "status": "missing_or_incomplete_fastq"}

    work = LOCAL_WORK / isolate
    work.mkdir(parents=True, exist_ok=True)
    fq1, fq2 = work / "R1.fastq", work / "R2.fastq"
    t0 = time.time()
    source_pairs, sampling_warning = reservoir_downsample(
        fqs[0], fqs[1], fq1, fq2, target_pairs,
        seed + zlib.crc32(isolate.encode("utf-8")) % 100000,
    )
    downsample_sec = time.time() - t0

    t1 = time.time()
    g_reads, g_ident = run_minimap(G_MMI, fq1, fq2, threads, False)
    l_reads, l_ident = run_minimap(L_MMI, fq1, fq2, threads, True)
    map_sec = time.time() - t1

    tmp = out_npz.with_suffix(".tmp.npz")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        tmp,
        g_reads=g_reads, g_ident=g_ident,
        l_reads=l_reads, l_ident=l_ident,
        isolate=isolate, target_pairs=target_pairs,
        source_pairs=source_pairs, seed=seed,
        sampling_warning=sampling_warning or "",
        downsample_sec=downsample_sec, map_sec=map_sec,
        minimap2_version="2.31-r1302",
    )
    tmp.replace(out_npz)

    if not keep_work:
        for p in (fq1, fq2):
            try:
                p.unlink()
            except FileNotFoundError:
                pass
        try:
            work.rmdir()
        except OSError:
            pass

    return {
        "isolate": isolate, "status": "done",
        "source_pairs": source_pairs,
        "sampling_warning": sampling_warning,
        "graph_assigned": int(g_reads.sum()),
        "linear_assigned": int(l_reads.sum()),
        "downsample_sec": downsample_sec, "map_sec": map_sec,
    }


def process_isolate(*args) -> dict:
    isolate = args[0]
    try:
        return _process_isolate_unsafe(*args)
    except Exception as exc:
        return {
            "isolate": isolate,
            "status": "error",
            "error_type": type(exc).__name__,
            "error": str(exc)[-500:],
        }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--target-pairs", type=int, default=300_000)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--threads-per-worker", type=int, default=4)
    ap.add_argument("--seed", type=int, default=20261225)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--isolates", nargs="*")
    ap.add_argument("--isolate-file", type=Path)
    ap.add_argument("--out-dir", type=Path)
    ap.add_argument("--progress-file", type=Path)
    ap.add_argument("--failure-file", type=Path)
    ap.add_argument("--keep-work", action="store_true")
    args = ap.parse_args()

    global OUT_DIR, PROGRESS, FAILURES
    if args.out_dir:
        OUT_DIR = args.out_dir
    if args.progress_file:
        PROGRESS = args.progress_file
    if args.failure_file:
        FAILURES = args.failure_file

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    P0_OUT.mkdir(parents=True, exist_ok=True)
    if args.isolate_file:
        isolates = [
            line.strip() for line in args.isolate_file.read_text(encoding="utf-8")
            if line.strip() and not line.lstrip().startswith("#")
        ]
    elif args.isolates:
        isolates = args.isolates
    else:
        # Only the 76 isolates in the paired real-vs-wgsim QC table.
        import csv
        depth_csv = (
            ROOT / "data" / "05_results" / "wp15_real_reads" /
            "real_vs_wgsim_per_isolate.csv"
        )
        with depth_csv.open(encoding="utf-8") as fh:
            isolates = [r["isolate"] for r in csv.DictReader(fh)]
    isolates = sorted(set(isolates))
    if args.limit:
        isolates = isolates[:args.limit]

    results = []
    atomic_json(PROGRESS, {
        "status": "running", "total": len(isolates), "completed": 0,
        "target_pairs": args.target_pairs, "workers": args.workers,
        "started_at": time.strftime("%Y-%m-%d %H:%M:%S"),
    })

    if args.workers <= 1:
        for i, iso in enumerate(isolates, 1):
            res = process_isolate(
                iso, args.target_pairs, args.threads_per_worker,
                args.seed, args.keep_work)
            results.append(res)
            atomic_json(PROGRESS, {
                "status": "running", "total": len(isolates), "completed": i,
                "last": res, "target_pairs": args.target_pairs,
                "updated_at": time.strftime("%Y-%m-%d %H:%M:%S"),
            })
            print(f"[{i}/{len(isolates)}] {res}", flush=True)
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            futs = {
                ex.submit(
                    process_isolate, iso, args.target_pairs,
                    args.threads_per_worker, args.seed, args.keep_work
                ): iso for iso in isolates
            }
            for i, fut in enumerate(as_completed(futs), 1):
                res = fut.result()
                results.append(res)
                atomic_json(PROGRESS, {
                    "status": "running", "total": len(isolates), "completed": i,
                    "last": res, "target_pairs": args.target_pairs,
                    "updated_at": time.strftime("%Y-%m-%d %H:%M:%S"),
                })
                print(f"[{i}/{len(isolates)}] {res}", flush=True)

    errors = [r for r in results if r.get("status") in {"error", "missing_or_incomplete_fastq"}]
    if errors:
        atomic_json(FAILURES, errors)
    atomic_json(PROGRESS, {
        "status": "complete_with_errors" if errors else "complete",
        "total": len(isolates),
        "completed": len(results),
        "n_errors": len(errors),
        "results": results,
        "target_pairs": args.target_pairs,
        "finished_at": time.strftime("%Y-%m-%d %H:%M:%S"),
    })


if __name__ == "__main__":
    main()
