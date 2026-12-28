#!/usr/bin/env python3
"""Add P0-7..P0-10 summary tables to the R8 P0 Source Data staging directory."""
from __future__ import annotations

import csv
import hashlib
import os
import shutil
from pathlib import Path

ROOT = Path(os.environ.get("PANPATH_ROOT") or Path(__file__).resolve().parents[3])
P0 = ROOT / "data" / "05_results" / "wp24_p0_controls"
STAGE = P0 / "PanPath_SourceData_R8_P0"

FILES = {
    "p0_7_canonical_retrain": [
        "p0_7_gpu_summary.json",
        "p0_7_gpu_metrics.csv",
        "p0_7_gpu_details.json",
        "gpu_run_complete.json",
    ],
    "p0_8_within_fold_selection": [
        "p0_8_summary_gpu.json",
        "p0_8_within_fold_selection_gpu.csv",
        "p0_8_same_solver_comparison.json",
        "p0_8_same_solver_comparison.csv",
    ],
    "p0_9_metadata_audit": [
        "p0_9_metadata_audit.json",
        "testing_standard_counts.csv",
        "laboratory_method_counts.csv",
        "insertion_year_counts.csv",
        "phenotype_counts.csv",
    ],
    "p0_10_shell_cloud_condition": [
        "p0_10_summary_gpu.json",
        "p0_10_condition_gains_gpu.csv",
        "design_gpu.json",
    ],
}

OLD_ROW = "| Table S48 | Output and script manifest | See `MANIFEST.csv` in this archive and Supplementary Table S48 |"
NEW_ROWS = """| Table S48 | P0-7 strict canonical-label retraining | `p0_7_canonical_retrain/p0_7_gpu_summary.json`; `p0_7_gpu_metrics.csv`; `p0_7_gpu_details.json` |
| Table S49 | P0-8 fold-local ANOVA selection and same-solver comparison | `p0_8_within_fold_selection/p0_8_summary_gpu.json`; `p0_8_within_fold_selection_gpu.csv`; `p0_8_same_solver_comparison.json/.csv` |
| Table S50 | P0-10 shell/cloud conditional gains and collinearity | `p0_10_shell_cloud_condition/p0_10_summary_gpu.json`; `p0_10_condition_gains_gpu.csv`; `design_gpu.json` |
| Table S51 | P0-9 retained metadata and laboratory/year holdout feasibility | `p0_9_metadata_audit/p0_9_metadata_audit.json`; standard/method/year/phenotype CSV counts |
| Table S52 | Output and script manifest | See `MANIFEST.csv` in this archive and Supplementary Table S52 |"""


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest().upper()


def main() -> None:
    STAGE.mkdir(parents=True, exist_ok=True)
    copied = []
    for subdir, names in FILES.items():
        src_dir = P0 / subdir
        dst_dir = STAGE / subdir
        dst_dir.mkdir(parents=True, exist_ok=True)
        for name in names:
            src = src_dir / name
            if not src.exists():
                print(f"MISSING {src}")
                continue
            dst = dst_dir / name
            shutil.copy2(src, dst)
            copied.append(dst.relative_to(STAGE).as_posix())
            print(f"COPIED {copied[-1]}")

    readme = STAGE / "README.md"
    text = readme.read_text(encoding="utf-8")
    text = text.replace("Version: R8-P0  ", "Version: R8-P0.1 (adds P0-7 to P0-10)  ")
    text = text.replace("Supplementary Tables S42–S48", "Supplementary Tables S42–S52")
    if OLD_ROW in text:
        text = text.replace(OLD_ROW, NEW_ROWS)
    elif "Table S48 | P0-7" not in text:
        text += "\n\n## R8-P0.1 additions\n\n" + NEW_ROWS + "\n"
    extra = """

## P0-7 to P0-10 interpretation notes

- P0-7 regenerated folds after strict canonical label merging; it is not the same denominator/fold realization as the frozen 33-endpoint benchmark.
- P0-8 selection used only outer-training labels. The fixed k curve is not nested-CV tuning, and the observed k=100 peak must not be described as a selected deployment hyperparameter without inner validation.
- P0-9 is a metadata-availability audit. `date_inserted` is a database timestamp; no true submitting-laboratory or specimen-collection-year field was available.
- P0-10 conditional increments are predictive associations among correlated P/S/C feature blocks, not causal mediation effects.
"""
    if "## P0-7 to P0-10 interpretation notes" not in text:
        text += extra
    readme.write_text(text, encoding="utf-8")

    files = sorted(p for p in STAGE.rglob("*") if p.is_file() and p.name != "MANIFEST.csv")
    manifest = STAGE / "MANIFEST.csv"
    with manifest.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["relative_path", "bytes", "sha256"])
        for p in files:
            rel = p.relative_to(STAGE).as_posix()
            if rel == "MANIFEST.csv":
                continue
            w.writerow([rel, p.stat().st_size, sha256(p)])
    print(f"MANIFEST files={len(files)}")

    archive_base = P0 / "PanPath_SourceData_R8_P0.1"
    zip_path = shutil.make_archive(str(archive_base), "zip", root_dir=STAGE)
    print(f"ZIP {zip_path}")


if __name__ == "__main__":
    main()
