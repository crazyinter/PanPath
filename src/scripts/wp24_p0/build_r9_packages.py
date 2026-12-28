#!/usr/bin/env python3
"""Build R9 code archive and augment the full Source Data archive."""
from __future__ import annotations

import os
import zipfile
from pathlib import Path

ROOT = Path(os.environ.get("PANPATH_ROOT") or Path(__file__).resolve().parents[3])
PAPER = ROOT / "paper"
P0 = ROOT / "data" / "05_results" / "wp24_p0_controls"
R8_FULL_ZIP = P0 / "PanPath_SourceData_R8_FULL.zip"
R9_SOURCE_ZIP = P0 / "PanPath_SourceData_R9.zip"
R9_CODE_ZIP = ROOT.parent / "PanPath_R9_code.zip"

CODE_DIRS = ["src", "configs", "environment", "tests", "docs"]
CODE_FILES = ["README.md", "LICENSE", "pyproject.toml", ".gitignore", ".gitattributes"]
EXCLUDE_PARTS = {"__pycache__", ".pytest_cache", ".ipynb_checkpoints", ".git"}
EXCLUDE_SUFFIX = {".pyc", ".pyo"}

AUDIT_FILES = [
    PAPER / "R9_crossref_check.json",
    PAPER / "R9_citation_map.json",
    PAPER / "R9_reference_audit.json",
    PAPER / "R9_reference_audit.csv",
]


def build_code_zip() -> int:
    if R9_CODE_ZIP.exists():
        R9_CODE_ZIP.unlink()
    count = 0
    with zipfile.ZipFile(R9_CODE_ZIP, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for d in CODE_DIRS:
            base = ROOT / d
            if not base.exists():
                continue
            for p in base.rglob("*"):
                if not p.is_file():
                    continue
                if any(part in EXCLUDE_PARTS for part in p.relative_to(ROOT).parts):
                    continue
                if p.suffix in EXCLUDE_SUFFIX:
                    continue
                zf.write(p, Path("PanPath") / p.relative_to(ROOT))
                count += 1
        for name in CODE_FILES:
            p = ROOT / name
            if p.exists():
                zf.write(p, Path("PanPath") / name)
                count += 1
    print(f"CODE {R9_CODE_ZIP} files={count} bytes={R9_CODE_ZIP.stat().st_size}")
    return count


def build_source_zip() -> int:
    if not R8_FULL_ZIP.exists():
        raise SystemExit(f"Missing {R8_FULL_ZIP}")
    if R9_SOURCE_ZIP.exists():
        R9_SOURCE_ZIP.unlink()
    count = 0
    with zipfile.ZipFile(R8_FULL_ZIP, "r") as src, zipfile.ZipFile(R9_SOURCE_ZIP, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as dst:
        for info in src.infolist():
            data = src.read(info.filename)
            if info.filename == "README.md":
                text = data.decode("utf-8")
                text = text.replace("Version: R8-P0.5-full", "Version: R9")
                if "R9 citation and cross-reference audit" not in text:
                    text += "\n\n## R9 audit addendum\n\n`paper_audit/` contains machine-readable citation-order, table/figure-coverage and reference-metadata checks generated for the R9 manuscript.\n"
                data = text.encode("utf-8")
            dst.writestr(info, data)
            count += 1
        for p in AUDIT_FILES:
            if p.exists():
                dst.write(p, Path("paper_audit") / p.name)
                count += 1
                print(f"AUDIT {p.name}")
    print(f"SOURCE {R9_SOURCE_ZIP} entries={count} bytes={R9_SOURCE_ZIP.stat().st_size}")
    return count


if __name__ == "__main__":
    build_code_zip()
    build_source_zip()
