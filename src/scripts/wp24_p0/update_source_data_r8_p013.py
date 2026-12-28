#!/usr/bin/env python3
"""Add P0-13 same-protocol XGBoost outputs to the R8 P0 Source Data archive."""
from __future__ import annotations

import csv
import hashlib
import os
import shutil
from pathlib import Path

ROOT = Path(os.environ.get("PANPATH_ROOT") or Path(__file__).resolve().parents[3])
P0 = ROOT / "data" / "05_results" / "wp24_p0_controls"
SRC = P0 / "p0_13_same_protocol_baselines"
STAGE = P0 / "PanPath_SourceData_R8_P0"

ROOT_FILES = [
    "p0_13_same_protocol_summary.json",
    "p0_13_same_protocol_metrics.csv",
    "p0_13_details.json",
    "endpoint_design.json",
    "progress.json",
    "fit_complete.json",
    "table_s54_snippet.md",
]

NOTE = """

## P0-13 same-protocol tree baseline notes

- P0-13 reuses the P0-7 canonical 33 endpoints, labels, ST groups, outer folds and pooled out-of-fold average precision.
- XGBoost is a fixed, non-nested-tuned histogram-tree sensitivity model. `scale_pos_weight` is computed separately in each training fold.
- The archive includes 66 drug-by-representation prediction NPZ files (`predictions_xgb/*.npz`) and endpoint/bootstrap details.
- This is not a tuned LightGBM/KMA/ARIBA/CARD/RGI/PanKA benchmark; literature metrics from different cohorts or evaluation definitions must not be pooled with these values.
- Supplementary Table S54 contains the macro summary; Table S55 is the machine-readable manifest.
"""


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest().upper()


def main() -> None:
    if not SRC.exists():
        raise SystemExit(f"Missing P0-13 directory: {SRC}")
    STAGE.mkdir(parents=True, exist_ok=True)
    copied: list[str] = []

    dst_root = STAGE / "p0_13_same_protocol_baselines"
    dst_pred = dst_root / "predictions_xgb"
    dst_pred.mkdir(parents=True, exist_ok=True)

    for name in ROOT_FILES:
        src = SRC / name
        if not src.exists():
            print(f"MISSING {src}")
            continue
        dst = dst_root / name
        shutil.copy2(src, dst)
        rel = dst.relative_to(STAGE).as_posix()
        copied.append(rel)
        print(f"COPIED {rel}")

    pred_files = sorted((SRC / "predictions_xgb").glob("*.npz"))
    for src in pred_files:
        dst = dst_pred / src.name
        shutil.copy2(src, dst)
    copied.extend(
        (dst_pred / src.name).relative_to(STAGE).as_posix() for src in pred_files
    )
    print(f"COPIED predictions_xgb/*.npz count={len(pred_files)}")

    readme = STAGE / "README.md"
    text = readme.read_text(encoding="utf-8") if readme.exists() else "# PanPath R8 P0 Source Data\n"
    text = text.replace(
        "Version: R8-P0.3",
        "Version: R8-P0.4 (adds P0-13 same-protocol XGBoost baseline)",
    )
    if "Supplementary Table S54" in text and "Supplementary Table S55" not in text:
        text = text.replace("Supplementary Table S54", "Supplementary Tables S54–S55")
    if "P0-13 same-protocol tree baseline notes" not in text:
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

    archive_base = P0 / "PanPath_SourceData_R8_P0.4"
    zip_path = shutil.make_archive(str(archive_base), "zip", root_dir=STAGE)
    print(f"ZIP {zip_path}")


if __name__ == "__main__":
    main()
