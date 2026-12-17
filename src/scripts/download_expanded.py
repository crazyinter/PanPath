"""批量下载扩大基因组的 fna/gff/faa（HTTPS，并发，带重试与 gzip 校验）。

下载到 data/01_raw/genomes/{accession}/，已存在且通过校验的文件跳过。
用法（WSL panpath-ml）：python src/scripts/download_expanded.py
"""
from __future__ import annotations

import csv
import gzip
import sys
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
GENOME_DIR = PROJECT_ROOT / "data/01_raw/genomes"
SUFFIXES = ["_genomic.fna.gz", "_genomic.gff.gz", "_protein.faa.gz"]
MAX_WORKERS = 8


def build_jobs() -> list[tuple[str, str, Path]]:
    jobs = []
    with open(
        PROJECT_ROOT / "data/03_processed/expanded_genomes.csv",
        encoding="utf-8",
    ) as fh:
        for row in csv.DictReader(fh):
            acc = row["accession"]
            base = row["ftp"].rstrip("/").split("/")[-1]
            https = row["ftp"].replace("ftp://", "https://")
            out_dir = GENOME_DIR / acc
            out_dir.mkdir(parents=True, exist_ok=True)
            for suf in SUFFIXES:
                jobs.append((https + "/" + base + suf, acc, out_dir / (base + suf)))
    return jobs


def valid_gzip(path: Path) -> bool:
    try:
        with gzip.open(path, "rb") as fh:
            fh.read(1024)
        return path.stat().st_size > 0
    except Exception:
        return False


def download(url: str, dest: Path, retries: int = 3) -> tuple[bool, str]:
    if dest.exists() and valid_gzip(dest):
        return True, "skip"
    for attempt in range(retries):
        try:
            tmp = dest.with_suffix(dest.suffix + ".part")
            urllib.request.urlretrieve(url, tmp)
            tmp.replace(dest)
            if valid_gzip(dest):
                return True, "ok"
        except Exception as exc:  # noqa: BLE001
            if attempt == retries - 1:
                return False, str(exc)
    return False, "failed"


def main() -> None:
    jobs = build_jobs()
    print(f"待下载文件 {len(jobs)} 个，并发 {MAX_WORKERS}")
    ok = fail = skip = 0
    failures = []
    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as pool:
        futures = {pool.submit(download, url, dest): (acc, dest.name)
                   for url, acc, dest in jobs}
        for fut in as_completed(futures):
            acc, name = futures[fut]
            success, msg = fut.result()
            if not success:
                fail += 1
                failures.append((acc, name, msg))
            elif msg == "skip":
                skip += 1
            else:
                ok += 1
    print(f"完成：新下载 {ok}，跳过 {skip}，失败 {fail}")
    for item in failures[:20]:
        print("失败:", item)


if __name__ == "__main__":
    main()
