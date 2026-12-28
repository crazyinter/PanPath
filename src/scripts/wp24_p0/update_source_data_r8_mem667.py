#!/usr/bin/env python3
"""Add the repaired-C28 MEM667 increment to the R8 P0 Source Data archive."""
from __future__ import annotations

import csv
import hashlib
import os
import shutil
from pathlib import Path

ROOT = Path(os.environ.get("PANPATH_ROOT") or Path(__file__).resolve().parents[3])
P0 = ROOT / "data" / "05_results" / "wp24_p0_controls"
LIVERPOOL = ROOT / "data" / "06_external" / "liverpool"
STAGE = P0 / "PanPath_SourceData_R8_P0"

FILES = {
    "p0_4b_mem667_c28": [
        P0 / "p0_4b_mem667_c28" / "p0_4b_metrics_long.csv",
        P0 / "p0_4b_mem667_c28" / "p0_4b_details.json",
        P0 / "p0_4b_mem667_c28" / "st_cluster_bootstrap" / "p0_4b_st_cluster_bootstrap.csv",
        P0 / "p0_4b_mem667_c28" / "st_cluster_bootstrap" / "p0_4b_st_cluster_bootstrap.json",
    ],
    "p0_4_real_depth": [
        P0 / "p0_4_real_depth" / "p0_4_mem667_summary.json",
        P0 / "p0_4_real_depth" / "p0_4_mem667_bootstrap.json",
        P0 / "p0_4_real_depth" / "p0_4_mem667_drug_summary.csv",
        P0 / "p0_4_real_depth" / "c28_repair_progress.json",
        P0 / "p0_4_real_depth" / "c28_repair_failures.json",
    ],
    "c28_repair_evidence": [
        LIVERPOOL / "real_depth_evidence_300k" / "C28.npz",
    ],
}

MEM667_ROW = "| Table S53 | MEM667 repaired-C28 binary/log-count models and ST intervals | `p0_4b_mem667_c28/p0_4b_metrics_long.csv`; `p0_4b_mem667_c28/st_cluster_bootstrap/p0_4b_st_cluster_bootstrap.csv`; `p0_4_real_depth/p0_4_mem667_summary.json`; `c28_repair_evidence/C28.npz` |"
OLD_MANIFEST_ROW = "| Table S53 | Output and script manifest | See `MANIFEST.csv` in this archive and Supplementary Table S53 |"
NEW_MANIFEST_ROW = "| Table S54 | Output and script manifest | See `MANIFEST.csv` in this archive and Supplementary Table S54 |"

MEM667_NOTE = """
## MEM667 repaired-run increment notes

- MEM667 is a post-freeze completeness sensitivity cohort: 120 resistant and 547 susceptible isolates after recovered C28 was added.
- The frozen MEM666 results and P0-4c depth/background scenarios remain the primary pre-specified real-depth analysis; MEM667 does not overwrite them.
- C28 was verified by byte size, MD5, gzip integrity, deterministic 300,000-pair remapping and MLST ST131.
- MEM667 is phenotype-enriched. Low default-threshold sensitivity and low locked-threshold PPV mean it is ranking/enrichment evidence, not prospective clinical classification.
"""


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest().upper()


def main() -> None:
    STAGE.mkdir(parents=True, exist_ok=True)
    copied = []
    for subdir, sources in FILES.items():
        dst_dir = STAGE / subdir
        dst_dir.mkdir(parents=True, exist_ok=True)
        for src in sources:
            if not src.exists():
                print(f"MISSING {src}")
                continue
            dst = dst_dir / src.name
            shutil.copy2(src, dst)
            copied.append(dst.relative_to(STAGE).as_posix())
            print(f"COPIED {copied[-1]}")

    readme = STAGE / "README.md"
    text = readme.read_text(encoding="utf-8")
    text = text.replace(
        "Version: R8-P0.2 (adds P0-11)",
        "Version: R8-P0.3 (adds MEM667 repaired-C28 increment and P0-11)",
    )
    text = text.replace("Supplementary Tables S42–S53", "Supplementary Tables S42–S54")
    text = text.replace("Supplementary Tables S42-S53", "Supplementary Tables S42–S54")

    if MEM667_ROW not in text:
        if OLD_MANIFEST_ROW in text:
            text = text.replace(OLD_MANIFEST_ROW, MEM667_ROW + "\n" + NEW_MANIFEST_ROW)
        elif NEW_MANIFEST_ROW in text:
            marker = "| Table S52 |"
            idx = text.index(marker)
            line_end = text.index("\n", idx) + 1
            text = text[:line_end] + MEM667_ROW + "\n" + text[line_end:]
        else:
            text += "\n\n" + MEM667_ROW + "\n" + NEW_MANIFEST_ROW + "\n"

    old_c28 = "- C28/SRR34729538 R1 was subsequently recovered and passed byte-size, MD5 and gzip integrity checks; it remains outside MEM666 until repaired remapping and an explicit MEM667 increment are completed."
    new_c28 = "- C28/SRR34729538 R1 was recovered, passed byte-size/MD5/gzip checks, was assigned ST131 and completed deterministic 300,000-pair remapping; it is included only in the separate MEM667 increment, not the frozen MEM666/P0-4c tables."
    text = text.replace(old_c28, new_c28)
    if "C28/SRR34729538 is excluded from MEM666" in text and new_c28 not in text:
        text = text.replace(
            "- C28/SRR34729538 is excluded from MEM666 because repeated R1 transfers failed MD5/gzip validation; R2 passed validation.",
            new_c28,
        )

    if "## MEM667 repaired-run increment notes" not in text:
        text += MEM667_NOTE

    readme.write_text(text, encoding="utf-8")

    files = sorted(p for p in STAGE.rglob("*") if p.is_file() and p.name != "MANIFEST.csv")
    manifest = STAGE / "MANIFEST.csv"
    with manifest.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["relative_path", "bytes", "sha256"])
        for p in files:
            w.writerow([p.relative_to(STAGE).as_posix(), p.stat().st_size, sha256(p)])
    print(f"MANIFEST files={len(files)}")

    archive_base = P0 / "PanPath_SourceData_R8_P0.3"
    zip_path = shutil.make_archive(str(archive_base), "zip", root_dir=STAGE)
    print(f"ZIP {zip_path}")


if __name__ == "__main__":
    main()
