#!/usr/bin/env python3
"""Build R10 code and Source Data archives.

The Source Data zip starts from the verified R9 archive (broad legacy tables)
and overlays the canonical R10 primary outputs, exact-fold XGBoost rerun,
corrected S41 audit and manuscript-facing R10 documents.  Superseded
fold-mismatch prediction archives are intentionally not copied.
"""
from __future__ import annotations

import csv
import hashlib
import io
import json
import sys
import zipfile
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
PAPER = ROOT / "paper"
P0 = ROOT / "data" / "05_results" / "wp24_p0_controls"
FIG = ROOT / "data" / "05_results" / "figures"
R9_SOURCE = P0 / "PanPath_SourceData_R9.zip"
R10_SOURCE = P0 / "PanPath_SourceData_R10.zip"
R10_CODE = ROOT.parent / "PanPath_R10_code.zip"

CODE_DIRS = ["src", "configs", "environment", "tests", "docs"]
CODE_FILES = ["README.md", "LICENSE", "pyproject.toml", ".gitignore", ".gitattributes"]
EXCLUDE_PARTS = {"__pycache__", ".pytest_cache", ".ipynb_checkpoints", ".git"}
EXCLUDE_SUFFIX = {".pyc", ".pyo"}

PAPER_FILES = [
    "PanPath_正文_EN_R10_canonical.md",
    "PanPath_Supplementary_EN_R10_canonical.md",
    "PanPath_Supplementary_Notes_R10.md",
    "cover_letter_R10.md",
    "ncomms_reporting_summary.md",
    "PanPath_R10_双审意见逐条修改清单.md",
    "PanPath_R10_response_to_reviewers.md",
    "PanPath_R10.1_response_to_reviewers.md",
    "PanPath_R10.2_response_to_reviewers.md",
    "R10_release_notes.md",
    "R10_crossref_check.json",
    "R10_source_data_display_manifest.csv",
]

R10_FILES = [
    P0 / "r10_primary_canonical" / "r10_canonical_primary_metrics.csv",
    P0 / "r10_primary_canonical" / "r10_canonical_primary_summary.json",
    P0 / "r10_primary_canonical" / "r10_fold_alignment_audit.json",
    P0 / "r10_primary_canonical" / "r10_s41_wide_integer_distance.json",
    FIG / "fig2_canonical_r10.png",
]

P07_FILES = [
    "p0_7_canonical_retrain/p0_7_gpu_summary.json",
    "p0_7_canonical_retrain/p0_7_gpu_metrics.csv",
    "p0_7_canonical_retrain/p0_7_gpu_details.json",
    "p0_7_canonical_retrain/endpoint_design_gpu.json",
]

P013_FILES = [
    "p0_13_same_protocol_baselines/p0_13_same_protocol_summary.json",
    "p0_13_same_protocol_baselines/p0_13_same_protocol_metrics.csv",
    "p0_13_same_protocol_baselines/p0_13_details.json",
    "p0_13_same_protocol_baselines/endpoint_design.json",
    "p0_13_same_protocol_baselines/fit_complete.json",
    "p0_13_same_protocol_baselines/progress.json",
]

P01_GLOB = "p0_1_endpoints/*"
P04_FILES = [
    "p0_4b_mem667_c28/p0_4b_metrics_long.csv",
    "p0_4b_mem667_c28/p0_4b_details.json",
]
P12_FILES = [
    "p0_12_kp_strict/p0_12_kp_strict_summary.json",
    "p0_12_kp_strict/p0_12_kp_strict_metrics.csv",
    "p0_12_kp_strict/p0_12_endpoint_bootstrap.json",
    "p0_12_kp_strict/global_folds.csv",
    "p0_12_kp_strict/fold_assignment.json",
]

# Historical images retained for provenance but not referenced by R10.2 text.
LEGACY_UNREFERENCED_FIGURES = {
    "framework_diagram.png",
    "panpath_framework.png",
    "graphical_abstract.png",
    "wp3_coverage.png",
    "wp3_phenotype.png",
    "wp35_grouped_cv.png",
    "wp4_33antibiotics.png",
    "wp5_full_fusion.png",
    "wp5_fusion.png",
    "wp5_mut_freq.png",
    "wp6_real_phenotype.png",
    "wp8_coa_compare.png",
    "wp9_robust_validation.png",
}

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r10_make_display_manifest import validate_archive_paths  # noqa: E402


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def add_file(zf: zipfile.ZipFile, path: Path, arcname: str, manifest: list[dict]) -> None:
    if not arcname.startswith((
        "paper_r10/", "r10_primary_canonical/", "figures/", "display_figures/"
    )):
        arcname = f"r10_overlay/{arcname}"
    if not path.exists() or not path.is_file():
        manifest.append({"path": str(path), "arcname": arcname, "status": "missing"})
        print(f"MISSING {path}")
        return
    zf.write(path, arcname)
    manifest.append({
        "source": str(path),
        "arcname": arcname,
        "bytes": path.stat().st_size,
        "sha256": sha256(path),
        "status": "added",
    })
    print(f"ADD {arcname} ({path.stat().st_size})")


def add_glob(zf: zipfile.ZipFile, pattern: str, prefix: str, manifest: list[dict]) -> None:
    for p in sorted(P0.glob(pattern)):
        if p.is_file():
            add_file(zf, p, f"{prefix}/{p.name}", manifest)


def add_dir_npz(zf: zipfile.ZipFile, rel_dir: str, prefix: str, manifest: list[dict]) -> None:
    d = P0 / rel_dir
    if not d.exists():
        print(f"MISSING DIR {d}")
        return
    for p in sorted(d.glob("*.npz")):
        add_file(zf, p, f"{prefix}/{p.name}", manifest)


def build_code_zip() -> int:
    if R10_CODE.exists():
        R10_CODE.unlink()
    count = 0
    with zipfile.ZipFile(R10_CODE, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for d in CODE_DIRS:
            base = ROOT / d
            if not base.exists():
                continue
            for p in base.rglob("*"):
                if not p.is_file():
                    continue
                rel_parts = p.relative_to(ROOT).parts
                if any(part in EXCLUDE_PARTS for part in rel_parts):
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
    print(f"CODE {R10_CODE} files={count} bytes={R10_CODE.stat().st_size}")
    return count


def build_source_zip() -> int:
    if not R9_SOURCE.exists():
        raise SystemExit(f"Missing R9 source zip: {R9_SOURCE}")
    if R10_SOURCE.exists():
        R10_SOURCE.unlink()

    manifest: list[dict] = []
    figure_classification = {
        "current_display_items": [],
        "legacy_not_in_manuscript": [],
        "note": "Legacy/unreferenced images are retained for provenance under a separate directory and are not current manuscript display items.",
    }
    count = 0
    with zipfile.ZipFile(R9_SOURCE, "r") as src, \
         zipfile.ZipFile(R10_SOURCE, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as dst:
        for info in src.infolist():
            dst.writestr(info, src.read(info.filename))
            count += 1

        readme = """# PanPath R10 Source Data update

This archive overlays the verified R9 Source Data archive with R10 canonical-label outputs.

Primary benchmark: 9,412 isolates, 91,037 endpoint-isolate pairs, 33 canonical endpoints, regenerated lineage folds; macro AP 0.7990 graph versus 0.5773 MG1655 linear reference.

Legacy frozen 90,185-pair outputs remain under their original directories and are explicitly labelled as mechanistic/sensitivity controls.

**Two-layer P0-13 warning.** The R9 base directory `p0_13_same_protocol_baselines/` is retained only as fold-mismatch provenance. Its earlier XGBoost estimates (graph AP 0.8748 and linear AP 0.6272) were produced before the exact P0-7 fold vectors were enforced and must not be quoted as R10 same-fold results. The R10 values (XGB graph AP 0.87365 and XGB linear AP 0.63306) are in `r10_overlay/p0_13_same_protocol_baselines_r10_lrfold/`; exact row/label/fold alignment is audited in `r10_primary_canonical/r10_fold_alignment_audit.json`. The separate pre-R10 prediction archives on disk are not copied into this zip.

Key R10 directories:

- `paper_r10/`: English main text, Supplementary Information, Supplementary Notes, cover letter and Reporting Summary.
- `R10_source_data_display_manifest.csv`: item-by-item figure/table-to-archive index, including SI Markdown anchors and raw-data paths.
- `display_figures/`: manuscript and SI display images referenced by the manifest.
- `r10_primary_canonical/`: primary per-endpoint metrics, summary, fold audit and corrected S41 distance audit.
- `r10_overlay/p0_7_canonical_retrain/`: canonical LR summary/metrics and OOF NPZ predictions.
- `r10_overlay/p0_13_same_protocol_baselines_r10_lrfold/`: exact saved-fold XGBoost rerun.
- `r10_overlay/label_audit/`: strict canonical label table, conflicts and drug-name mapping.
- `r10_overlay/p0_12_kp_strict/`: strict K. pneumoniae fold summary, metrics and fold assignments.
- `r10_overlay/mem667_c28/`: repaired real-read post-freeze check.

Generated: {ts}
""".format(ts=datetime.now().isoformat(timespec="seconds"))
        dst.writestr("R10_UPDATE_README.md", readme)
        count += 1

        for name in PAPER_FILES:
            add_file(dst, PAPER / name, f"paper_r10/{name}", manifest)
            count += 1
        display_manifest = PAPER / "R10_source_data_display_manifest.csv"
        if display_manifest.exists():
            dst.write(display_manifest, "R10_source_data_display_manifest.csv")
            manifest.append({
                "source": str(display_manifest),
                "arcname": "R10_source_data_display_manifest.csv",
                "bytes": display_manifest.stat().st_size,
                "sha256": sha256(display_manifest),
                "status": "added",
            })
            count += 1
        for p in R10_FILES:
            prefix = "figures" if p.suffix == ".png" else "r10_primary_canonical"
            add_file(dst, p, f"{prefix}/{p.name}", manifest)
            count += 1
        if FIG.exists():
            for p in sorted(FIG.glob("*.png")):
                if p.name in LEGACY_UNREFERENCED_FIGURES:
                    arcname = f"display_figures/legacy_not_in_manuscript/{p.name}"
                    figure_classification["legacy_not_in_manuscript"].append(arcname)
                else:
                    arcname = f"display_figures/{p.name}"
                    figure_classification["current_display_items"].append(arcname)
                add_file(dst, p, arcname, manifest)
                count += 1
        for rel in P07_FILES:
            add_file(dst, P0 / rel, f"p0_7_canonical_retrain/{Path(rel).name}", manifest)
            count += 1
        add_dir_npz(dst, "p0_7_canonical_retrain/predictions_gpu",
                    "p0_7_canonical_retrain/predictions_gpu", manifest)
        count += len([x for x in manifest if x["arcname"].startswith("p0_7_canonical_retrain/predictions_gpu/")])

        for rel in P013_FILES:
            add_file(dst, P0 / rel, f"p0_13_same_protocol_baselines_r10_lrfold/{Path(rel).name}", manifest)
            count += 1
        add_dir_npz(dst, "p0_13_same_protocol_baselines/predictions_xgb",
                    "p0_13_same_protocol_baselines_r10_lrfold/predictions_xgb", manifest)
        count += len([x for x in manifest if x["arcname"].startswith("p0_13_same_protocol_baselines_r10_lrfold/predictions_xgb/")])

        add_glob(dst, P01_GLOB, "label_audit", manifest)
        count += len([x for x in manifest if x["arcname"].startswith("label_audit/")])
        for rel in P04_FILES:
            add_file(dst, P0 / rel, f"mem667_c28/{Path(rel).name}", manifest)
            count += 1
        for rel in P12_FILES:
            add_file(dst, P0 / rel, f"p0_12_kp_strict/{Path(rel).name}", manifest)
            count += 1

        manifest_bytes = json.dumps({
            "generated": datetime.now().isoformat(timespec="seconds"),
            "release": "v0.6.2-r10",
            "r9_base": str(R9_SOURCE),
            "r9_base_sha256": sha256(R9_SOURCE),
            "display_figure_classification": figure_classification,
            "files": manifest,
        }, ensure_ascii=False, indent=2).encode("utf-8")
        dst.writestr("R10_MANIFEST.json", manifest_bytes)
        count += 1

    with zipfile.ZipFile(R10_SOURCE, "r") as zf:
        archive_names = set(zf.namelist())
        display_rows = list(csv.DictReader(io.StringIO(
            zf.read("R10_source_data_display_manifest.csv").decode("utf-8-sig")
        )))
        validate_archive_paths(display_rows, archive_names)
        legacy_names = [
            n for n in archive_names
            if n.startswith("display_figures/") and Path(n).name in LEGACY_UNREFERENCED_FIGURES
        ]
        misplaced = [n for n in legacy_names if "/legacy_not_in_manuscript/" not in n]
        if misplaced:
            raise SystemExit(f"Legacy figures outside quarantine directory: {misplaced}")

    print(f"SOURCE {R10_SOURCE} entries={count} bytes={R10_SOURCE.stat().st_size}")
    missing = [x for x in manifest if x["status"] == "missing"]
    if missing:
        print(f"WARNING missing {len(missing)} files")
    return count


if __name__ == "__main__":
    build_code_zip()
    build_source_zip()
