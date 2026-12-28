#!/usr/bin/env python3
"""用 Range 分页拉取 E. coli 实验室 AST 记录(evidence=Laboratory Method)，写 JSONL。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import json
import subprocess
import sys
import time
from pathlib import Path

BASE = "https://www.bv-brc.org/api/genome_amr/"
FILTER = "and(eq(taxon_id,562),eq(evidence,Laboratory%20Method))"
FIELDS = [
    "genome_id", "genome_name", "antibiotic", "resistant_phenotype",
    "evidence", "testing_standard", "laboratory_typing_method",
    "measurement_value", "measurement_unit", "date_inserted",
]
PAGE = 5000
TOTAL = 266659
OUT = (_ROOT / "data/04_external/bvbrc/ecoli_ast_lab.jsonl")


def fetch(start, retries=5):
    end = start + PAGE
    select = ",".join(FIELDS)
    url = f"{BASE}?{FILTER}&select({select})"
    header = f"Range: items={start}-{end}"
    for attempt in range(retries):
        try:
            proc = subprocess.run(
                ["curl", "-sS", "--max-time", "120", "-H", header, url],
                capture_output=True, text=True,
            )
            if proc.returncode != 0:
                raise RuntimeError(proc.stderr.strip())
            rows = json.loads(proc.stdout)
            if not isinstance(rows, list):
                raise RuntimeError(proc.stdout[:200])
            return rows
        except Exception as exc:  # noqa: BLE001
            wait = 2 ** attempt
            print(f"  start={start} attempt={attempt+1} failed: {exc}; retry in {wait}s", flush=True)
            time.sleep(wait)
    raise RuntimeError(f"fetch failed at start={start}")


def main():
    OUT.parent.mkdir(parents=True, exist_ok=True)
    start = 0
    if OUT.exists():
        with OUT.open() as fh:
            start = sum(1 for _ in fh)
        print(f"resume from {start} rows", flush=True)

    total = start
    with OUT.open("a") as out_fh:
        while start < TOTAL:
            rows = fetch(start)
            if not rows:
                break
            for row in rows:
                out_fh.write(json.dumps(row, ensure_ascii=False) + "\n")
            total += len(rows)
            start += len(rows)
            print(f"start={start} got={len(rows)} total={total}", flush=True)
    print(f"DONE total={total} -> {OUT}", flush=True)


if __name__ == "__main__":
    sys.exit(main())
