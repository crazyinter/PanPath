#!/usr/bin/env python3
"""分页拉取 BV-BRC 大肠杆菌(taxon_id=562) 全部 AST 记录，写 JSONL。"""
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
FIELDS = [
    "genome_id", "genome_name", "antibiotic", "resistant_phenotype",
    "evidence", "testing_standard", "laboratory_typing_method",
    "measurement_value", "measurement_unit", "date_inserted",
]
PAGE = 5000
OUT = (_ROOT / "data/04_external/bvbrc/ecoli_ast_raw.jsonl")


def fetch(offset, retries=4):
    select = ",".join(FIELDS)
    url = f"{BASE}?eq(taxon_id,562)&select({select})&limit({PAGE},{offset})"
    for attempt in range(retries):
        try:
            proc = subprocess.run(
                ["curl", "-sS", "--max-time", "120", url],
                capture_output=True, text=True,
            )
            if proc.returncode != 0:
                raise RuntimeError(proc.stderr.strip())
            rows = json.loads(proc.stdout)
            if not isinstance(rows, list):
                raise RuntimeError(f"unexpected payload: {proc.stdout[:200]}")
            return rows
        except Exception as exc:  # noqa: BLE001
            wait = 2 ** attempt
            print(f"  offset={offset} attempt={attempt+1} failed: {exc}; retry in {wait}s", flush=True)
            time.sleep(wait)
    raise RuntimeError(f"fetch failed at offset={offset} after retries")


def main():
    OUT.parent.mkdir(parents=True, exist_ok=True)
    start_offset = 0
    if OUT.exists():
        with OUT.open() as fh:
            start_offset = sum(1 for _ in fh)
        print(f"resume from existing {start_offset} rows", flush=True)

    total = start_offset
    offset = start_offset
    with OUT.open("a") as out_fh:
        while True:
            rows = fetch(offset)
            if not rows:
                break
            for row in rows:
                out_fh.write(json.dumps(row, ensure_ascii=False) + "\n")
            total += len(rows)
            print(f"offset={offset} got={len(rows)} total={total}", flush=True)
            if len(rows) < PAGE:
                break
            offset += PAGE
    print(f"DONE total={total} -> {OUT}", flush=True)


if __name__ == "__main__":
    sys.exit(main())
