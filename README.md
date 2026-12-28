# PanPath

**Discriminative pangenome coordinates for bacterial resistance prediction across reference and validation designs.**

PanPath turns reference construction from a convention into a measurable and optimisable problem. It provides a unified gene-family coordinate system and matched linear/presence controls, scaling and reference-budget analyses, a submodular facility-location algorithm for choosing reference genomes under a budget, lineage-grouped statistical controls, real-read depth/background experiments, and per-fold reference construction evaluations across bacterial species.

## Central proposition

Within the fixed linear-probe and fixed binary one-hop filtering protocols tested here, predictive performance tracks the **completeness and traceable organisation of reference coordinates** more strongly than the tested adjacency-propagation variant. This is a scope-limited modelling conclusion, not a general claim that graph topology is irrelevant to all model classes. Across *Escherichia coli*, *Staphylococcus aureus* and *Klebsiella pneumoniae*:

- under the R10 strict canonical-label benchmark, a species-wide family library raises macro out-of-fold average precision from 0.5773 (MG1655 single-strain workflow) to 0.7990 in 9,412 *E. coli* isolates and 91,037 endpoint–isolate pairs (paired difference +0.2217; endpoint-bootstrap interval [+0.1827,+0.2635]; 33/33 endpoints positive);
- in the frozen-label mechanism batch, fixed-order partition analysis assigns most incremental signal to the intermediate **shell** partition, while Shapley and reference-resampling analyses show that this share is order- and reference-sampling-dependent;
- in frozen fixed-column coverage-mask experiments, masked-matrix performance saturates at one third to one half of the selected coordinate space, earlier than node coverage; these curves do not represent de novo reference reconstruction;
- the reported 40-of-308/99.8% statement is a fixed family-matrix column-mask/coverage-selection result. The separate P0-5 true reference-rebuild experiment gave macro AP 0.7865 at k=40 versus 0.7908 at k=308 (difference −0.0043; interval [−0.0086, −0.0001]), with k=308 retained as the legacy simulation-batch comparator;
- under the fixed filtering and presence-based models tested, matched-dimension and coordinate-completeness controls explain the observed gains better than the tested adjacency-propagation variant; this does not rule out learnable graph neural networks or attention message passing.

## Repository layout

```
PanPath/
├── src/
│   ├── panpath/          # core package
│   │   ├── data/         # pangenome loaders
│   │   ├── features/     # CDS I/O, k-mer, ESM embedding, functional labels, fusion
│   │   ├── wp1_graph/    # dual-scale pangenome construction
│   │   ├── wp2_annotation/  # R-PGAT, hypergraph, evidence-set encoder, SSL, multilabel
│   │   └── wp3_clinical/    # clinical read-inference pipeline
│   └── scripts/          # 190+ workflow, analysis, download and audit scripts
├── data/05_results/      # frozen result JSONs and rendered figures (small files only)
├── docs/                 # study plan, WBS, data manifest, environment guide, stage reports
├── environment/          # environment.yml and requirements.txt
├── tests/                # smoke test
├── paper/                # current English R10 manuscript, SI, Notes, response letter and audit files
├── pyproject.toml
└── LICENSE               # MIT
```

Large raw inputs (genomes, reads, alignments, indices, model weights) are **not** stored in the repository; see [Data](#data) below.

## Installation

```bash
# 1. Create the environment
conda env create -f environment/environment.yml
conda activate panpath
# or: python -m pip install -r environment/requirements.txt

# 2. Install the package (editable)
python -m pip install -e .

# 3. Run the smoke test
pytest
```

## Reproducing the results

Maintained analysis and plotting entry points resolve the repository root from `PANPATH_ROOT` when set and otherwise infer it from the script location, so they run after cloning without editing machine-specific paths. Historical one-off download helpers may retain operator-specific source-disk defaults but accept environment overrides or are archived outside the reproducible entry-point list. Set `PANPATH_ROOT` explicitly when invoking a workflow from outside the repository layout:

```bash
# Linux / macOS
export PANPATH_ROOT=/path/to/PanPath
# Windows PowerShell
$env:PANPATH_ROOT = "C:\path\to\PanPath"
```

Intermediate indexes and scratch files are written under `PANPATH_WORK`, which defaults to `<root>/.work`. Point it at a native Linux filesystem (for example `export PANPATH_WORK=/root/panpath_work`) to avoid drvfs overhead on WSL; the directory is git-ignored.

Key entry points and the display items they reproduce:

| Analysis | Entry script | Output directory | Display item |
|---|---|---|---|
| S1 scaling + bootstrap uncertainty | `src/scripts/s1_uncertainty.py` | `data/05_results/wp19_scaling/` | Fig. 3; Table S34 |
| S5 principled selection + 20 random subsets per budget | `src/scripts/s5_fast.py` | `data/05_results/wp23_selection/` | Fig. 4; Table 3; Table S35 |
| S6b strict per-fold inductive *S. aureus* | `src/scripts/s6b_sa_inductive_cv.py` | `data/05_results/wp24b_inductive/` | Fig. 5; Table 4; Table S33 |
| Per-fold reference rebuild for S6b | `src/scripts/run_sa_inductive_build.sh`, `build_sa_anchor_perfold.py` | `data/08_saureus/inductive_folds/` | prerequisite for S6b |
| S6 fixed-pangenome control (transductive) | `src/scripts/s6_saureus_cv.py` | `data/05_results/wp24_saureus/` | comparison against S6b |
| R10 canonical primary audit and Fig. 2 | `src/scripts/wp24_p0/r10_build_primary_canonical.py` | `data/05_results/wp24_p0_controls/r10_primary_canonical/` | Table 1; Fig. 2; Table S48 |
| R10 wide-integer S41 distance recomputation | `src/scripts/wp24_p0/r10_recompute_s41_distance.py` | `data/05_results/wp24_p0_controls/r10_primary_canonical/` | Table S41 |
| R10 cross-reference and Source Data manifest checks | `src/scripts/wp24_p0/check_r10_crossrefs.py`, `r10_make_display_manifest.py` | `paper/R10_*.json`, `paper/R10_source_data_display_manifest.csv` | submission audit |
| R10 code/Source Data packaging | `src/scripts/wp24_p0/build_r10_packages.py` | `PanPath_R10_code.zip`; `PanPath_SourceData_R10.zip` | release archives |
| P0-12 strict fold-specific *K. pneumoniae* rebuild | `src/scripts/wp24_p0/p0_12_kp_strict_folds.py`, `run_p0_12_parallel.sh`, `p0_12_postprocess.py` | `data/05_results/wp24_p0_controls/p0_12_kp_strict/` | Fig. 5c; Table S54 |
| P0-13 exact saved-fold XGBoost baseline | `src/scripts/wp24_p0/p0_13_xgb_same_protocol.py` | R10 Source Data: `r10_overlay/p0_13_same_protocol_baselines_r10_lrfold/`; base directory is pre-R10 fold-mismatch provenance only | Table S55 and Source Data |

The `wp24_p0` scripts write per-unit NPZ/JSON checkpoints and logs under `data/05_results/wp24_p0_controls/`; interrupted batch runs can be resumed by rerunning the same command. For P0-12, `run_p0_12_parallel.sh` accepts `PANPATH_ROOT`, `PANPATH_PYTHON`, fold count, PPanGGOLiN/minimap2 thread counts and bootstrap count; completed reference databases, mappings and per-genome evidence files are reused. WSL bioinformatics executables can be overridden with the corresponding `PANPATH_*` variables used by each script and related `P0*_WORK` variables.

Frozen JSONs, CSVs and rendered figures for reported workflows are committed under `data/05_results/` when repository size permits, so the reported numbers can be inspected without rerunning the full pipeline.

## Data

The repository ships frozen results, cohort manifests and phenotype matrices but not the large source files. Source data and the scripts that retrieve them:

- **BV-BRC** — genomes, contigs and susceptibility records (`download_genomes.sh`)
- **ENA** — real sequencing reads (`download_real_reads.sh`, `download_ebi_ecoli.sh`)
- **University of Liverpool DataCat** — the 762-isolate external cohort (`download_liverpool.sh`)
- **EUCAST** — v15.0 breakpoint tables (`download_eucast.sh`)
- **CARD / UniProt / VFDB** — functional and resistance label databases

External bioinformatics tools used by the workflows include minigraph, PPanGGOLiN, minimap2, MMseqs2, Roary, Panaroo, ggCaller and PanTA; versions are pinned in `environment/` and the supplementary resource list.

## License

Released under the [MIT License](LICENSE).

## Citation

*Discriminative pangenome coordinates for bacterial resistance prediction across reference and validation designs.*

- Code repository: https://github.com/crazyinter/PanPath
- Earlier Zenodo archive (pre-R10): https://doi.org/10.5281/zenodo.25590180

The fourth-round source-data revision is identified by Git tag and GitHub Release `v0.6.2-r10`. Earlier `v0.6.0-r10` and `v0.6.1-r10` releases remain immutable. The earlier Zenodo DOI is a pre-R10 archive only; an R10-specific Zenodo DOI will be added only after a versioned Zenodo deposit and author metadata are finalized. No pre-R10 DOI should be labelled as the R10 archive.
