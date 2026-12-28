## PanPath R10.2 source-data consistency revision (`v0.6.2-r10`)

This snapshot addresses the fourth-round source-data and disclosure review. It does not change scientific results or add experiments.

### R10.2 changes

- Fixed the two manifest rows that referenced `r10_canonical_primary_summary.json` without its `r10_primary_canonical/` directory prefix.
- Rebuilt `R10_source_data_display_manifest.csv` with separate path, script, notes, controlled status and `raw_export_included` fields. Path columns contain archive paths or `NONE`; explanatory sentences are in `notes`.
- Added archive-path validation to the manifest generator and final package builder. The build fails if a non-sentinel archive path is absent.
- Moved 13 historical/unreferenced PNGs in the Source Data archive to `display_figures/legacy_not_in_manuscript/` and recorded the classification in `R10_MANIFEST.json`.
- Marked SI Figs. S10 and S11 as identical reproductions of main-text Figs. 4 and 5.
- Replaced the uncertain AI-assistance wording with a factual Fig. 1 image-generation disclosure: Seedream 5.5 through Doubao/ByteDance, December 2026, author-selected workflow content and review; no generated quantitative plot or result.
- Updated the peer-review tag to `v0.6.2-r10` in the main text, Cover Letter, Reporting Summary and README.

### Primary R10 results retained

- 9,412 isolates; 91,037 endpoint–isolate pairs; 33 canonical endpoints.
- Canonical LR macro AP: graph 0.7990 versus linear workflow 0.5773; Δ +0.2217; endpoint-bootstrap interval [+0.1827, +0.2635]; 33/33 positive.
- Exact P0-7-fold XGBoost: graph AP 0.87365 and linear AP 0.63306.

### Identifiers

- Current peer-review tag/release: `v0.6.2-r10`.
- Preserved earlier releases: `v0.6.1-r10` and `v0.6.0-r10`.
- Zenodo DOI `10.5281/zenodo.25590180` remains a pre-R10 archive. An R10-specific Zenodo DOI remains pending deposit credentials and final author metadata.
