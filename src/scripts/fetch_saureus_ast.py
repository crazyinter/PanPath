#!/usr/bin/env python3
"""Page through all BV-BRC Staphylococcus aureus (taxon_id=1280) AMR records."""
import json, subprocess, sys, time
from pathlib import Path

BASE = "https://www.bv-brc.org/api/genome_amr/"
FIELDS = ["genome_id", "genome_name", "antibiotic", "resistant_phenotype",
          "evidence", "testing_standard", "laboratory_typing_method",
          "measurement_value", "measurement_unit"]
PAGE = 5000
OUT = Path(r"G:\DoubaoData\chats\2026-12-17\PanPath\data\08_saureus\bvbrc\saureus_ast_raw.jsonl")


def fetch(offset, retries=4):
    select = ",".join(FIELDS)
    url = f"{BASE}?eq(taxon_id,1280)&select({select})&limit({PAGE},{offset})"
    for attempt in range(retries):
        p = subprocess.run(["curl", "-sS", "--max-time", "180", "-A",
                           "Mozilla/5.0", url], capture_output=True, text=True)
        if p.returncode != 0:
            time.sleep(2 ** attempt); continue
        try:
            rows = json.loads(p.stdout)
        except json.JSONDecodeError:
            time.sleep(2 ** attempt); continue
        if isinstance(rows, list):
            return rows
    raise RuntimeError(f"fetch failed offset={offset}")


def main():
    OUT.parent.mkdir(parents=True, exist_ok=True)
    offset = 0
    if OUT.exists():
        offset = sum(1 for _ in OUT.open())
    total = offset
    with OUT.open("a") as fh:
        while True:
            rows = fetch(offset)
            if not rows:
                break
            for r in rows:
                fh.write(json.dumps(r, ensure_ascii=True) + "\n")
            total += len(rows)
            print(f"offset={offset} got={len(rows)} total={total}", flush=True)
            if len(rows) < PAGE:
                break
            offset += PAGE
    print("DONE", total)


if __name__ == "__main__":
    sys.exit(main())
