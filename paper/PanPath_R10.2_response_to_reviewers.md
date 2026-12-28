# Response to the fourth-round source-data review (R10.2)

We thank the reviewer for the machine-level archive checks. The five points have been addressed without changing the scientific results. The revised peer-review tag is `v0.6.2-r10`; earlier releases remain available.

## P1. Two manifest rows omitted the `r10_primary_canonical/` prefix

**Fixed.** Both `Main Figure 2` and `Main Table 1` now use the complete archive path:

`r10_primary_canonical/r10_canonical_primary_summary.json`

The same correction was applied to both `declared_source_paths` and `archive_location`.

To prevent regression, `r10_make_display_manifest.py` now validates every non-sentinel `archive_location` token against the Source Data zip member list, allowing directory prefixes and Markdown anchors. `build_r10_packages.py` repeats the validation against the final zip and aborts the build if any path is absent.

## P2. Explanatory sentences were mixed into path/script columns

**Fixed.** The manifest schema now separates machine-readable fields from prose:

- `declared_source_paths`: repository/archive paths or `NONE`;
- `generation_or_audit_script`: script name(s) or `NONE`;
- `archive_location`: zip paths, Markdown anchors or `NONE`;
- `notes`: human-readable provenance and limitations;
- `protocol_scope`: canonical, exact-fold, frozen legacy or display-only scope;
- `r10_status`: controlled status vocabulary;
- `raw_export_included`: `TRUE`/`FALSE`.

The 45 historical rows without an explicit raw Source Files block are marked `NONE` in the path/script fields where appropriate, carry `display-only: SI Markdown only, no row-level export`, and have `raw_export_included=FALSE`.

## P3. Unreferenced images were mixed with current display figures

**Fixed in the archive layout.** The 13 historical or superseded PNGs listed in the review are now stored under:

`display_figures/legacy_not_in_manuscript/`

They remain available for provenance but are not presented as current manuscript figures. `R10_MANIFEST.json` now contains a `display_figure_classification` object with `current_display_items`, `legacy_not_in_manuscript`, and an explicit note that the legacy files are not current display items. The current framework figure remains `display_figures/fig_framework.png`.

## P4. SI Figs. S9–S11 reused main-text artwork without reproduction labels

**Fixed.** SI Fig. S10 and S11 now begin with:

> Reproduced from main-text Fig. 4 (Fig. 5) for reader reference; identical artwork.

SI Fig. S9 already stated that it reproduced the scaling relationship. The manifest notes for these rows also identify the identical main-figure artwork.

## P5. GenAI disclosure needed concrete facts and verification

**Clarified using the retained image metadata and project generation history.** The current `fig_framework.png` file contains generated-image content metadata from the Doubao service and was written on 24 December 2026. The disclosure therefore no longer says only that the tool “assisted with drafting” or implies an unverified vector rebuild. It now states:

> Seedream 5.5, accessed through the Doubao image-generation service (ByteDance; December 2026), generated the raster schematic artwork for Fig. 1 from author-specified workflow content. The authors selected the scientific components and reviewed the output against the implemented pipeline; the figure is schematic, and the manuscript text, equations and tables provide the authoritative definitions. The tool did not generate or analyse numerical results and did not produce data plots, microscopy images or clinical images.

The same factual scope is used in the main-text Acknowledgements, Cover Letter, Reporting Summary and display manifest. We did not claim that all labels and arrows were manually redrawn because the retained artifact is the generated raster and we do not have a separate vector-redraw source file. If the editorial office requires the original prompt or generation record, it can be supplied from the local generation/session history.

## Verification

- Cross-reference checker: 147-word abstract; 55 references in first-citation order; 6 main figures, 4 main tables, 12 SI figures and 60 SI tables all cited.
- Manifest: 82 rows; no `SS` label duplication; all archive locations validated against the final zip.
- Zip checks: code and Source Data archives pass `testzip()` with no duplicate member names.
- Git: tag `v0.6.2-r10`; GitHub Release includes the rebuilt code and Source Data archives.

Author metadata and an R10-specific Zenodo DOI remain external blockers and were not fabricated.
