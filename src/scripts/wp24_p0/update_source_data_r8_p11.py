#!/usr/bin/env python3
"""Add P0-11 propagation-control outputs to the R8 P0 Source Data archive."""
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
    "p0_11_propagation_control": [
        "p0_11_summary_gpu.json",
        "p0_11_propagation_metrics.csv",
        "graph_design.json",
        "gpu_run_complete.json",
    ],
}

P11_ROW = "| Table S52 | P0-11 full-cohort fixed propagation and degree-preserving null | `p0_11_propagation_control/p0_11_summary_gpu.json`; `p0_11_propagation_metrics.csv`; `graph_design.json` |"
OLD_MANIFEST_ROW = "| Table S52 | Output and script manifest | See `MANIFEST.csv` in this archive and Supplementary Table S52 |"
NEW_MANIFEST_ROW = "| Table S53 | Output and script manifest | See `MANIFEST.csv` in this archive and Supplementary Table S53 |"

P11_NOTE = """
## P0-11 interpretation notes

- All three P0-11 arms have 22,319 columns and use identical frozen folds and solver.
- The rewired graph preserves node degrees but changes biological neighbourhood overlap and feature density; equal column count is not equal nonzero count.
- P0-11 tests a fixed binary one-hop filter only. It is not a learned GNN, attention, adaptive edge-weight or density-matched propagation benchmark.
"""


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest().upper()


def replace_between(text: str, start_marker: str, end_marker: str, replacement: str) -> str:
    if start_marker not in text or end_marker not in text:
        return text
    start = text.index(start_marker)
    end = text.index(end_marker, start)
    return text[:start] + replacement + text[end:]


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
    text = text.replace("Version: R8-P0.1 (adds P0-7 to P0-10)",
                        "Version: R8-P0.2 (adds P0-11)")
    text = text.replace("Supplementary Tables S42–S52",
                        "Supplementary Tables S42–S53")

    if P11_ROW not in text:
        if OLD_MANIFEST_ROW in text:
            text = text.replace(OLD_MANIFEST_ROW, P11_ROW + "\n" + NEW_MANIFEST_ROW)
        elif NEW_MANIFEST_ROW in text:
            marker = "| Table S51 |"
            idx = text.index(marker)
            line_end = text.index("\n", idx) + 1
            text = text[:line_end] + P11_ROW + "\n" + text[line_end:]
        else:
            text += "\n\n" + P11_ROW + "\n" + NEW_MANIFEST_ROW + "\n"

    text = text.replace(
        "- C28/SRR34729538 is excluded from MEM666 because repeated R1 transfers failed MD5/gzip validation; R2 passed validation.",
        "- C28/SRR34729538 R1 was subsequently recovered and passed byte-size, MD5 and gzip integrity checks; it remains outside MEM666 until repaired remapping and an explicit MEM667 increment are completed."
    )

    if "## P0-11 interpretation notes" not in text:
        text += P11_NOTE

    readme.write_text(text, encoding="utf-8")

    files = sorted(p for p in STAGE.rglob("*") if p.is_file() and p.name != "MANIFEST.csv")
    manifest = STAGE / "MANIFEST.csv"
    with manifest.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["relative_path", "bytes", "sha256"])
        for p in files:
            w.writerow([p.relative_to(STAGE).as_posix(), p.stat().st_size, sha256(p)])
    print(f"MANIFEST files={len(files)}")

    archive_base = P0 / "PanPath_SourceData_R8_P0.2"
    zip_path = shutil.make_archive(str(archive_base), "zip", root_dir=STAGE)
    print(f"ZIP {zip_path}")


if __name__ == "__main__":
    main()
