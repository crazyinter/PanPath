#!/usr/bin/env python3
"""Add strict P0-12 KP outputs to the R8 P0 Source Data archive."""
from __future__ import annotations

import csv
import hashlib
import os
import shutil
from pathlib import Path

ROOT = Path(os.environ.get("PANPATH_ROOT") or Path(__file__).resolve().parents[3])
P0 = ROOT / "data" / "05_results" / "wp24_p0_controls"
SRC = P0 / "p0_12_kp_strict"
STAGE = P0 / "PanPath_SourceData_R8_P0"

ROOT_FILES = [
    "p0_12_kp_strict_summary.json",
    "p0_12_kp_strict_metrics.csv",
    "p0_12_endpoint_bootstrap.json",
    "fold_assignment.json",
    "global_folds.csv",
]

NOTE = """

## P0-12 strict fold-specific K. pneumoniae rebuild notes

- The 355 KP genomes were split into five lineage-disjoint folds (106 ST/untyped-singleton groups; seed 2026122712).
- PPanGGOLiN families, partitions, representative sequences and minimap2 indexes were rebuilt from each fold's 284 training genomes.
- Reported contrasts are persistent+shell AP minus persistent AP; per-drug intervals are ST/singleton-cluster bootstraps and the macro interval resamples ten paired endpoints.
- The earlier cohort-wide masking outputs are retained separately as leakage/mask-activity audits and are not strict fold-specific rebuilds.
- Fold-specific `reference_done.json` files are provided under `reference_metadata/fold_K.json`; large FASTQ, BAM and mapping intermediates are not duplicated in Source Data.
"""


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest().upper()


def main() -> None:
    if not SRC.exists():
        raise SystemExit(f"Missing P0-12 directory: {SRC}")
    dst_root = STAGE / "p0_12_kp_strict"
    meta_dir = dst_root / "reference_metadata"
    meta_dir.mkdir(parents=True, exist_ok=True)

    for name in ROOT_FILES:
        src = SRC / name
        if not src.exists():
            print(f"MISSING {src}")
            continue
        shutil.copy2(src, dst_root / name)
        print(f"COPIED {name}")

    for k in range(5):
        src = SRC / "work" / f"fold_{k}" / "reference_done.json"
        if src.exists():
            shutil.copy2(src, meta_dir / f"fold_{k}.json")
            print(f"COPIED reference_metadata/fold_{k}.json")

    readme = STAGE / "README.md"
    text = readme.read_text(encoding="utf-8") if readme.exists() else "# PanPath R8 P0 Source Data\n"
    text = text.replace(
        "Version: R8-P0.4",
        "Version: R8-P0.5 (adds strict P0-12 K. pneumoniae rebuild and P0-13 XGBoost baseline)",
    )
    if "P0-12 strict fold-specific K. pneumoniae rebuild notes" not in text:
        text += NOTE
    readme.write_text(text, encoding="utf-8")

    files = sorted(p for p in STAGE.rglob("*") if p.is_file() and p.name != "MANIFEST.csv")
    manifest = STAGE / "MANIFEST.csv"
    with manifest.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["relative_path", "bytes", "sha256"])
        for p in files:
            w.writerow([p.relative_to(STAGE).as_posix(), p.stat().st_size, sha256(p)])
    print(f"MANIFEST files={len(files)}")

    archive_base = P0 / "PanPath_SourceData_R8_P0.5"
    zip_path = shutil.make_archive(str(archive_base), "zip", root_dir=STAGE)
    print(f"ZIP {zip_path}")


if __name__ == "__main__":
    main()
