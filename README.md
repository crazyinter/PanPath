# PanPath

**Reference coordinates for genomic antimicrobial-resistance prediction: completeness, saturation and principled selection across bacterial species.**

PanPath turns reference construction from a convention into a measurable and optimisable problem. It provides a unified gene-family coordinate system and a topology-free control, a 25-point scaling analysis, a submodular facility-location algorithm for choosing reference genomes under a budget, and strict per-fold inductive evaluation across three bacterial species.

## Central proposition

The performance a reference delivers is governed by the **completeness and traceable organisation of its coordinates**, not by graph adjacency topology. Across *Escherichia coli*, *Staphylococcus aureus* and *Klebsiella pneumoniae*:

- a species-wide family library raises mean out-of-fold average precision from 0.575 (single strain) to 0.791 in *E. coli* (paired difference +0.216);
- roughly 95% of the gain resides in the intermediate **shell** partition; the rarest **cloud** nodes add little and are statistically neutral at small sample size;
- performance saturates at one third to one half of the node space, far earlier than node coverage;
- a submodular selection with a \(1-1/e\) guarantee reaches 99.8% of full performance with 40 of 308 construction genomes (covering only 73% of nodes);
- fixed one-/two-hop graph propagation gives no increment over a presence-only linear probe.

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
├── paper/                # manuscripts (EN/CN), supplementary information and change notes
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

All analysis scripts resolve the repository root without a hard-coded path. They use the `PANPATH_ROOT` environment variable when it is set; otherwise they infer the repository root from the script's own location, so the workflows run unchanged after cloning. Set the variable explicitly only when invoking the scripts from outside the repository layout:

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

Frozen JSONs and rendered figures for every workflow are committed under `data/05_results/`, so the reported numbers can be inspected without rerunning the full pipeline.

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

*Reference coordinates for genomic antimicrobial-resistance prediction: completeness, saturation and principled selection across bacterial species.*

- Code repository: https://github.com/crazyinter/PanPath
- Versioned archive (Zenodo): https://doi.org/10.5281/zenodo.25590180
