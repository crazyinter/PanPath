#!/usr/bin/env python3
"""Build the combined R8 Source Data archive.

The archive merges:
1. the reviewed R7 core source-data tree (Figures 1-7, Tables 1-6 and S28-S35);
2. the resumable R8 P0 incremental tree (P0-1 through P0-13);
3. the current strict-P0-12 Figure 5 image.

Historical R7 KP masking values are preserved under their original directories;
the strict replacement is under p0_12_kp_strict/.
"""
from __future__ import annotations

import csv
import hashlib
import os
import shutil
import zipfile
from pathlib import Path

ROOT = Path(os.environ.get("PANPATH_ROOT") or Path(__file__).resolve().parents[3])
P0 = ROOT / "data" / "05_results" / "wp24_p0_controls"
FIGURES = ROOT / "data" / "05_results" / "figures"
R7_ZIP = Path(os.environ.get("PANPATH_R7_SOURCE_ZIP") or (ROOT.parent / "PanPath_SourceData_R7.zip"))
R7_EXTRACT = P0 / "_r7_source_extract"
P0_STAGE = P0 / "PanPath_SourceData_R8_P0"
FULL_STAGE = P0 / "PanPath_SourceData_R8_FULL"

TOP_README = """# PanPath R8 Source Data

Version: R8-P0.5-full

This archive combines the core display-item source data with the R8 P0 robustness and external-validation outputs.

## Directory map

- `Figure1/`–`Figure7/`: source values and rendered images for main Figures 1–7.
- `Table1/`–`Table6/`: machine-readable values for main Tables 1–6.
- `TableS28/`–`TableS35/`: pre-P0 supplementary result tables.
- `New_Analyses/`: earlier reviewer-requested mechanism, leakage, threshold and benchmark summaries.
- `p0_1_label_audit/` through `p0_13_same_protocol_baselines/`: R8 P0-1–P0-13 result trees.
- `p0_4_real_depth/`, `p0_4b_mem667_c28/`, `c28_repair_evidence/`: exact-depth real-read and MEM667 increment files.
- `reference_metadata/` inside `p0_12_kp_strict/`: fold-specific KP reference construction counts.

## Supersession notes

- `p0_12_kp_strict/` is the strict fold-specific *K. pneumoniae* rebuild used for current Fig. 5c and Supplementary Table S54.
- The older R7 KP files (`TableS30/`, `Figure5/kp_inductive_summary.json`, and related mask-audit outputs) used one cohort-wide family clustering followed by prediction-time masking. They are preserved as historical leakage/mask audits and are not the strict P0-12 estimator.
- `p0_4b_mem667_c28/` is a post-freeze completeness increment. The frozen MEM666 and P0-4c depth/background scenarios remain in their original directories and are not overwritten.
- P0-13 is a fixed, non-nested-tuned XGBoost sensitivity baseline. It is not a KMA/ARIBA/CARD/RGI/LightGBM-tuned/PanKA benchmark.

Every file except `MANIFEST.csv` is listed with byte size and SHA256.
"""


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest().upper()


def copy_tree(src: Path, dst: Path) -> None:
    if not src.exists():
        print(f"MISSING TREE {src}")
        return
    dst.mkdir(parents=True, exist_ok=True)
    shutil.copytree(src, dst, dirs_exist_ok=True)
    print(f"COPIED TREE {src} -> {dst}")


def main() -> None:
    if not R7_ZIP.exists():
        raise SystemExit(f"Missing R7 zip: {R7_ZIP}")
    if not P0_STAGE.exists():
        raise SystemExit(f"Missing P0 stage: {P0_STAGE}")

    if R7_EXTRACT.exists():
        shutil.rmtree(R7_EXTRACT)
    R7_EXTRACT.mkdir(parents=True)
    with zipfile.ZipFile(R7_ZIP) as zf:
        zf.extractall(R7_EXTRACT)

    r7_roots = [p for p in R7_EXTRACT.iterdir() if p.is_dir()]
    r7_root = r7_roots[0] if len(r7_roots) == 1 else R7_EXTRACT

    if FULL_STAGE.exists():
        shutil.rmtree(FULL_STAGE)
    FULL_STAGE.mkdir(parents=True)

    for item in r7_root.iterdir():
        if item.name == "README.md":
            shutil.copy2(item, FULL_STAGE / "R7_CORE_README.md")
        elif item.is_dir():
            copy_tree(item, FULL_STAGE / item.name)
        else:
            shutil.copy2(item, FULL_STAGE / item.name)

    copy_tree(P0_STAGE, FULL_STAGE)
    p0_readme = FULL_STAGE / "README.md"
    if p0_readme.exists():
        shutil.copy2(p0_readme, FULL_STAGE / "P0_INCREMENT_README.md")
    (FULL_STAGE / "README.md").write_text(TOP_README, encoding="utf-8")

    new_fig5 = FIGURES / "fig_s6_species.png"
    if new_fig5.exists():
        target = FULL_STAGE / "Figure5" / "fig_s6_species.png"
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(new_fig5, target)
        print(f"UPDATED {target}")

    files = sorted(p for p in FULL_STAGE.rglob("*") if p.is_file() and p.name != "MANIFEST.csv")
    manifest = FULL_STAGE / "MANIFEST.csv"
    with manifest.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["relative_path", "bytes", "sha256"])
        for p in files:
            w.writerow([p.relative_to(FULL_STAGE).as_posix(), p.stat().st_size, sha256(p)])
    print(f"MANIFEST files={len(files)}")

    archive_base = P0 / "PanPath_SourceData_R8_FULL"
    zip_path = shutil.make_archive(str(archive_base), "zip", root_dir=FULL_STAGE)
    print(f"ZIP {zip_path}")


if __name__ == "__main__":
    main()
