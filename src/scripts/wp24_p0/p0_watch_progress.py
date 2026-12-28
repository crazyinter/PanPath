#!/usr/bin/env python3
"""External resumable progress watcher for P0-2/3 NPZ checkpoints.

Counts atomic final NPZ files every 60 s.  This remains accurate even when a
joblib generator buffers result delivery in the main runner.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

from p0_common import P0_ROOT, atomic_json, elapsed, log

PRED = P0_ROOT / "p0_2_3_dimension_prevalence" / "predictions"
OUT = P0_ROOT / "p0_2_3_dimension_prevalence" / "progress_external.json"
TOTAL = 2227 + 66  # compute units plus standardized frozen graph/linear units


def count_files() -> tuple[int, int, str | None]:
    final = tmp = 0
    newest = None
    newest_mtime = 0.0
    for p in PRED.rglob("*"):
        if not p.is_file():
            continue
        if p.name.endswith(".tmp.npz"):
            tmp += 1
        elif p.suffix == ".npz":
            final += 1
        try:
            mt = p.stat().st_mtime
            if mt > newest_mtime:
                newest_mtime = mt
                newest = p.name
        except OSError:
            pass
    return final, tmp, newest


def main() -> None:
    start = time.time()
    last = None
    while True:
        final, tmp, newest = count_files()
        rate = (final - (last[0] if last else final)) / max(time.time() - (last[1] if last else start), 1e-9)
        payload = {
            "final_npz": final,
            "tmp_npz": tmp,
            "expected_total_including_frozen": TOTAL,
            "completion_fraction": final / TOTAL,
            "units_per_sec_since_last_tick": rate,
            "elapsed_watcher": elapsed(),
            "newest_file": newest,
            "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
        }
        atomic_json(OUT, payload)
        log(f"files={final}/{TOTAL} tmp={tmp} rate={rate:.3f}/s newest={newest}",
            "p0_2_3_watch")
        last = (final, time.time())
        if final >= TOTAL:
            break
        time.sleep(60)


if __name__ == "__main__":
    main()
