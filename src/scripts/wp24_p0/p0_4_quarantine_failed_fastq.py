#!/usr/bin/env python3
"""Quarantine FASTQ files that failed whole-file gzip validation.

The downloader never deletes source data.  This utility renames a known bad
mate (and its stale validation marker) with a timestamped
``.corrupt_<timestamp>`` suffix so a resumed download can fetch a fresh copy.
It searches all configured FASTQ roots and writes an atomic JSON action log.
"""
from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path

_DEFAULT_ROOT = Path(
    os.environ.get("PANPATH_ROOT")
    or Path(__file__).resolve().parents[3]
).expanduser().resolve()
DEFAULT_ROOTS = [
    _DEFAULT_ROOT / "data" / "06_external" / "liverpool" / "real_reads" / "fastq"
]
_extra_roots = os.environ.get("PANPATH_EXTRA_FASTQ_ROOTS", "")
if _extra_roots:
    DEFAULT_ROOTS.extend(Path(x) for x in _extra_roots.split(os.pathsep) if x.strip())


def find_file(roots: list[Path], isolate: str, name: str) -> Path | None:
    for root in roots:
        candidate = root / isolate / name
        if candidate.exists():
            return candidate
    return None


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--failures", required=True)
    ap.add_argument("--fastq-root", action="append", default=[])
    ap.add_argument("--log", required=True)
    args = ap.parse_args()

    roots = [Path(x) for x in (args.fastq_root or DEFAULT_ROOTS)]
    failures = json.loads(Path(args.failures).read_text(encoding="utf-8"))
    stamp = time.strftime("%Y%m%d_%H%M%S")
    actions = []

    for item in failures:
        isolate = item.get("isolate")
        name = item.get("file")
        if not isolate or not name:
            continue
        path = find_file(roots, isolate, name)
        action = {"isolate": isolate, "file": name}
        if path is None:
            action.update(status="not_found")
            actions.append(action)
            continue

        quarantine = path.with_name(path.name + f".corrupt_{stamp}")
        if quarantine.exists():
            quarantine = path.with_name(
                path.name + f".corrupt_{stamp}_{int(time.time() * 1000) % 100000}"
            )
        path.rename(quarantine)
        action.update(status="quarantined", source=str(path), quarantined=str(quarantine),
                      bytes=quarantine.stat().st_size)

        marker = path.with_name(path.name + ".validated")
        if marker.exists():
            marker_q = marker.with_name(marker.name + f".stale_{stamp}")
            marker.rename(marker_q)
            action["stale_marker_quarantined"] = str(marker_q)
        actions.append(action)

    log_path = Path(args.log)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = log_path.with_suffix(log_path.suffix + ".tmp")
    tmp.write_text(json.dumps({
        "created_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "roots": [str(x) for x in roots],
        "n_actions": len(actions),
        "actions": actions,
    }, indent=2, ensure_ascii=False), encoding="utf-8")
    os.replace(tmp, log_path)
    print(json.dumps(actions, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
