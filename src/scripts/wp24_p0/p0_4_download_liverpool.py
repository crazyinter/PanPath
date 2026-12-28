#!/usr/bin/env python3
"""Resumable Liverpool ENA FASTQ downloader for P0-4 endpoint expansion.

Downloads paired FASTQ files for strictly labelled isolates of one or more
antibiotics.  Files are first written as ``<name>.fastq.gz.part`` and are only
renamed after gzip validation.  Existing validated files are skipped.  Source
files are never deleted.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd

ROOT = Path(
    os.environ.get("PANPATH_ROOT")
    or Path(__file__).resolve().parents[3]
).expanduser().resolve()
LIV = ROOT / "data" / "06_external" / "liverpool"
META = LIV / "meta_data_bv_brc_format.txt"
ENA = LIV / "real_reads" / "ena_run_map.csv"
DEFAULT_FASTQ = LIV / "real_reads" / "fastq"
OUT = ROOT / "data" / "05_results" / "wp24_p0_controls" / "p0_4_real_depth" / "downloads"


def atomic_json(path: Path, obj: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, indent=2, ensure_ascii=False), encoding="utf-8")
    tmp.replace(path)


def strict_labels(drug_query: str) -> pd.DataFrame:
    meta = pd.read_csv(META, sep="\t")
    mask = (
        (meta["laboratory_typing_method"] == "Disk diffusion")
        & meta["antibiotic"].astype(str).str.contains(drug_query, case=False, na=False)
        & meta["resistant_phenotype"].isin(["R", "S"])
    )
    sub = meta.loc[mask]
    grouped = sub.groupby("genome_id")["resistant_phenotype"].agg(
        lambda s: sorted(set(s))
    )
    strict = grouped[grouped.apply(lambda x: len(x) == 1)]
    out = strict.apply(lambda x: x[0]).rename("label").reset_index()
    return out


def validate_gzip(path: Path) -> tuple[bool, str]:
    if not path.exists() or path.stat().st_size < 1024 * 1024:
        return False, "file missing or smaller than 1 MiB"
    try:
        with gzip.open(path, "rb") as fh:
            while True:
                chunk = fh.read(8 * 1024 * 1024)
                if not chunk:
                    break
        return True, "ok"
    except Exception as exc:  # noqa: BLE001 - record any corrupt download
        return False, f"{type(exc).__name__}: {exc}"[:500]


def download_one(isolate: str, label: str, urls: list[str], fastq_root: Path,
                 force: bool = False, downloader: str = "aria2") -> dict:
    idir = fastq_root / isolate
    idir.mkdir(parents=True, exist_ok=True)
    result = {
        "isolate": isolate,
        "label": label,
        "started_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "files": [],
    }

    for raw_url in urls:
        url = "https://" + raw_url if raw_url.startswith("ftp://") else raw_url
        if url.startswith("ftp.sra.ebi.ac.uk/"):
            url = "https://" + url
        name = url.rstrip("/").split("/")[-1]
        final = idir / name
        part = idir / (name + ".part")
        marker = idir / (name + ".validated")

        ok = False
        msg = ""
        if final.exists() and not force and marker.exists() and final.stat().st_size >= 1024 * 1024:
            # The marker is written only after a successful gzip validation.
            # Trust it on restart to avoid re-reading hundreds of gigabytes.
            ok = True
            msg = "already_validated"
        elif final.exists() and not force:
            ok, msg = validate_gzip(final)
            if ok:
                marker.write_text("validated\n", encoding="utf-8")

        if not ok:
            last_error = ""
            download_ok = False
            for attempt in range(1, 41):
                if downloader == "aria2":
                    cmd = [
                        "aria2c", "-c", "-x", "8", "-s", "8", "-k", "1M",
                        "--file-allocation=none", "--max-tries=0",
                        "--retry-wait=8", "--connect-timeout=30",
                        "--timeout=120", "-d", str(idir), "-o", name, url,
                    ]
                    check_path = final
                else:
                    cmd = [
                        "curl", "-fL", "--http1.1",
                        "--retry", "3", "--retry-all-errors", "--retry-delay", "8",
                        "--connect-timeout", "30", "--speed-time", "180",
                        "--speed-limit", "5120", "-C", "-",
                        "-o", str(part), url,
                    ]
                    check_path = part
                proc = subprocess.run(cmd, capture_output=True, text=True)
                if proc.returncode == 0 and check_path.exists():
                    download_ok = True
                    break
                last_error = (proc.stderr or proc.stdout)[-1200:]
                time.sleep(min(60, 5 * attempt))
            if not download_ok:
                result.update(status="download_error", error=last_error,
                              attempts=40, downloader=downloader,
                              finished_at=time.strftime("%Y-%m-%d %H:%M:%S"))
                return result

            validate_path = final if downloader == "aria2" else part
            ok, msg = validate_gzip(validate_path)
            if not ok:
                result.update(status="validation_error", file=name, error=msg,
                              finished_at=time.strftime("%Y-%m-%d %H:%M:%S"))
                return result
            if downloader != "aria2":
                part.replace(final)
            marker.write_text("validated\n", encoding="utf-8")
            msg = "downloaded_validated"

        result["files"].append({"file": name, "status": msg,
                                "bytes": final.stat().st_size if final.exists() else 0})

    # Require paired _1/_2 files.
    r1 = sorted(idir.glob("*_1.fastq.gz"))
    r2 = sorted(idir.glob("*_2.fastq.gz"))
    if not r1 or not r2:
        result.update(status="missing_pair", finished_at=time.strftime("%Y-%m-%d %H:%M:%S"))
        return result
    result.update(status="done", bytes=sum(p.stat().st_size for p in r1 + r2),
                 finished_at=time.strftime("%Y-%m-%d %H:%M:%S"))
    return result


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--drug-query", default="meropenem")
    ap.add_argument("--labels", nargs="+", default=["R", "S"], choices=["R", "S"])
    ap.add_argument("--fastq-root", type=Path, default=DEFAULT_FASTQ)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--downloader", choices=["aria2", "curl"], default="aria2")
    ap.add_argument("--isolates", nargs="*")
    ap.add_argument("--run-name", default="",
                    help="Optional output suffix; use a distinct repair name.")
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    OUT.mkdir(parents=True, exist_ok=True)
    labels = strict_labels(args.drug_query)
    ena = pd.read_csv(ENA)
    df = labels.merge(ena, left_on="genome_id", right_on="isolate", how="inner")
    df = df[df["label"].isin(args.labels) & (df["library_layout"] == "PAIRED")]
    if args.isolates:
        df = df[df["isolate"].isin(args.isolates)]
    df = df.drop_duplicates("isolate").sort_values(["label", "isolate"], ascending=[False, True])

    tasks = []
    for row in df.itertuples(index=False):
        urls = [u for u in str(row.fastq_ftp).split(";") if u.strip()]
        if len(urls) >= 2:
            tasks.append((row.isolate, row.label, urls))

    suffix = args.run_name.strip() or "_".join(args.labels)
    progress_file = OUT / f"download_{args.drug_query}_{suffix}.json"
    failure_file = OUT / f"download_{args.drug_query}_{suffix}_failures.json"
    atomic_json(progress_file, {
        "status": "running", "total": len(tasks), "completed": 0,
        "fastq_root": str(args.fastq_root),
        "started_at": time.strftime("%Y-%m-%d %H:%M:%S"),
    })

    results = []
    failures = []
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futs = {
            pool.submit(download_one, iso, label, urls, args.fastq_root,
                        args.force, args.downloader): iso
            for iso, label, urls in tasks
        }
        for i, fut in enumerate(as_completed(futs), 1):
            iso = futs[fut]
            try:
                res = fut.result()
            except Exception as exc:  # noqa: BLE001
                res = {"isolate": iso, "status": "exception",
                       "error": f"{type(exc).__name__}: {exc}"}
            results.append(res)
            if res.get("status") != "done":
                failures.append(res)
            atomic_json(progress_file, {
                "status": "running", "total": len(tasks), "completed": i,
                "ok": sum(r.get("status") == "done" for r in results),
                "failed": len(failures), "last": res,
                "updated_at": time.strftime("%Y-%m-%d %H:%M:%S"),
                "fastq_root": str(args.fastq_root),
            })
            if i % 5 == 0 or res.get("status") != "done":
                print(f"[{i}/{len(tasks)}] {res}", flush=True)

    atomic_json(failure_file, failures)
    atomic_json(progress_file, {
        "status": "complete_with_errors" if failures else "complete",
        "total": len(tasks), "completed": len(results),
        "ok": sum(r.get("status") == "done" for r in results),
        "failed": len(failures), "results": results,
        "fastq_root": str(args.fastq_root),
        "finished_at": time.strftime("%Y-%m-%d %H:%M:%S"),
    })
    print(f"done: {len(results)-len(failures)}/{len(tasks)} ok, {len(failures)} failures")


if __name__ == "__main__":
    main()
