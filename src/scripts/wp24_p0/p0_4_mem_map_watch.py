#!/usr/bin/env python3
"""Watch MEM downloads and map validated isolates as soon as they are ready.

This is the resumable scheduler for the 120 R + 547 S expansion.  It never maps
a file that still has an aria2 control file or lacks the downloader's
``.validated`` marker.  Mapping outputs are individual atomic NPZ files; a
restart skips completed isolates.
"""
from __future__ import annotations

import argparse
import json
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import p0_4_raw_depth_map as mapper

P0_OUT = mapper.P0_OUT
PROGRESS = P0_OUT / "mem_expand_mapping_progress.json"
FAILURES = P0_OUT / "mem_expand_mapping_failures.json"
ISOLATE_FILE = P0_OUT / "mem_expand_isolates.txt"
DOWNLOAD_PROGRESS = [
    P0_OUT / "downloads" / "download_meropenem_R.json",
    P0_OUT / "downloads" / "download_meropenem_S.json",
]


def atomic_json(path: Path, obj: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, indent=2, ensure_ascii=False), encoding="utf-8")
    tmp.replace(path)


def download_active() -> tuple[bool, list[dict]]:
    states = []
    active = False
    for path in DOWNLOAD_PROGRESS:
        if not path.exists():
            active = True
            states.append({"file": path.name, "status": "missing"})
            continue
        try:
            d = json.loads(path.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            active = True
            states.append({"file": path.name, "status": "unreadable"})
            continue
        states.append({
            "file": path.name, "status": d.get("status"),
            "completed": d.get("completed"), "total": d.get("total"),
            "failed": d.get("failed"),
        })
        if d.get("status") == "running":
            active = True
    return active, states


def ready_isolates(isolates: list[str], attempted_failures: set[str]) -> list[str]:
    ready = []
    for iso in isolates:
        out_npz = mapper.OUT_DIR / f"{iso}.npz"
        if out_npz.exists():
            try:
                import numpy as np
                with np.load(out_npz) as d:
                    if "g_reads" in d and int(d["target_pairs"]) == 300_000:
                        continue
            except Exception:
                pass
        if iso in attempted_failures:
            continue
        fqs = mapper.resolve_fastqs(iso)
        if fqs is None:
            continue
        markers = [
            fqs[0].with_name(fqs[0].name + ".validated"),
            fqs[1].with_name(fqs[1].name + ".validated"),
        ]
        if all(m.exists() for m in markers):
            ready.append(iso)
    return ready


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--target-pairs", type=int, default=300_000)
    ap.add_argument("--seed", type=int, default=20261225)
    ap.add_argument("--poll-seconds", type=int, default=120)
    args = ap.parse_args()

    isolates = [
        x.strip() for x in ISOLATE_FILE.read_text(encoding="utf-8").splitlines()
        if x.strip() and not x.startswith("#")
    ]
    mapper.OUT_DIR.mkdir(parents=True, exist_ok=True)
    attempted_failures: set[str] = set()
    results = []
    started = time.strftime("%Y-%m-%d %H:%M:%S")

    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        while True:
            ready = ready_isolates(isolates, attempted_failures)
            if ready:
                futs = {
                    pool.submit(
                        mapper.process_isolate, iso, args.target_pairs,
                        args.threads, args.seed, False
                    ): iso for iso in ready
                }
                for fut in as_completed(futs):
                    iso = futs[fut]
                    try:
                        res = fut.result()
                    except Exception as exc:  # noqa: BLE001
                        res = {"isolate": iso, "status": "exception",
                               "error": f"{type(exc).__name__}: {exc}"}
                    results.append(res)
                    if res.get("status") in {"error", "missing_or_incomplete_fastq", "exception"}:
                        attempted_failures.add(iso)
                    done_npz = len(list(mapper.OUT_DIR.glob("*.npz")))
                    atomic_json(PROGRESS, {
                        "status": "running",
                        "isolates_in_list": len(isolates),
                        "npz_total_in_output_dir": done_npz,
                        "mapped_this_scheduler": sum(
                            r.get("status") in {"done", "skipped"} for r in results
                        ),
                        "failures_this_scheduler": len(attempted_failures),
                        "last": res,
                        "updated_at": time.strftime("%Y-%m-%d %H:%M:%S"),
                        "started_at": started,
                    })
                    print(f"{time.strftime('%H:%M:%S')} {res}", flush=True)

            active, dl_states = download_active()
            existing_ok = sum(
                1 for iso in isolates
                if (mapper.OUT_DIR / f"{iso}.npz").exists()
            )
            pending = len(isolates) - existing_ok - len(attempted_failures)
            atomic_json(PROGRESS, {
                "status": "waiting_downloads" if active else "finishing",
                "isolates_in_list": len(isolates),
                "valid_npz_estimate": existing_ok,
                "failed_or_unmapped": len(attempted_failures),
                "pending_not_ready": max(pending, 0),
                "downloads": dl_states,
                "updated_at": time.strftime("%Y-%m-%d %H:%M:%S"),
                "started_at": started,
            })
            if not active and not ready:
                break
            time.sleep(args.poll_seconds)

    failures = [r for r in results if r.get("status") not in {"done", "skipped"}]
    if failures:
        atomic_json(FAILURES, failures)
    atomic_json(PROGRESS, {
        "status": "complete_with_errors" if failures else "complete",
        "isolates_in_list": len(isolates),
        "valid_npz_estimate": sum(
            1 for iso in isolates if (mapper.OUT_DIR / f"{iso}.npz").exists()
        ),
        "failures": len(failures),
        "finished_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "results": results,
    })


if __name__ == "__main__":
    main()
