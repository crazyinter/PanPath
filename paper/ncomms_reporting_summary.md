# Reporting Summary — Nature Communications

**Manuscript title:** Discriminative pangenome coordinates for bacterial resistance prediction across reference and validation designs

This summary mirrors the Nature Portfolio Reporting Summary. Items that do not apply to this computational, secondary-data study are marked "Not applicable". Corresponding-author and author-identity fields remain placeholders pending the final author list.

## 1. Corresponding author and correspondence

- **Corresponding author:** [to be provided]
- **Contact e-mail:** [to be provided]
- **Materials and correspondence requests:** No new biological materials were generated. All data are public and identified by the accession lists in `data/accessions/`.

## 2. Study design

- **Study type:** Retrospective computational study using public genomic and phenotypic data; no new wet-lab experiments, human participants or animal subjects.
- **Sample size:**
  - R10 primary canonical *Escherichia coli* benchmark: 9,412 isolates, 33 endpoints and 91,037 labelled endpoint–isolate pairs, with regenerated lineage-grouped folds.
  - Legacy frozen *E. coli* protocol: 9,412 isolates, 33 original-spelling columns and 90,185 labelled pairs with the original folds, retained for scaling, partition, budget, propagation and dimension controls.
  - *Staphylococcus aureus*: 400 isolates, 111 grouping units (81 known STs plus 30 untyped singleton groups).
  - *Klebsiella pneumoniae*: 355 isolates, ten tasks, 105 known ST groups plus one pooled group of 22 ST-missing isolates (106 grouping units).
  - External University of Liverpool: 762 isolates; eight directly interpreted disk-diffusion drugs; exact-depth real-read validation focuses on a meropenem-enriched subset.
- **Data exclusions:** The canonical audit began with 266,659 AST records; 108,502 had parseable binary labels, 103,214 genome–drug keys were resolved, 158 hard conflicts were excluded, and 103,056 strict non-conflicting keys remained. Endpoints with fewer than 100 resistant or 100 susceptible isolates defined the 33 R10 canonical endpoints and 91,037 modelling pairs. The legacy frozen matrix used original drug spellings and contained 90,185 pairs. Intermediate labels were removed before binary analysis; the MIC intermediate band and ATU were removed under EUCAST v15.0.
- **Replication:** All stochastic steps use fixed seeds. Internal results use sequence-type-grouped five-fold cross-validation; multi-seed and resampling controls are reported in the Supplementary Information and the seed/resampling table.
- **Randomization:** Not applicable (no allocation of experimental units); random node subsets and random genome subsets use seeded pseudo-random streams.
- **Blinding:** Not applicable (computational analysis of existing records).

## 3. Software and code

- **Code repository:** https://github.com/crazyinter/PanPath (MIT licence).
- **Peer-review code version:** Git tag/GitHub Release `v0.6.2-r10` at https://github.com/crazyinter/PanPath. The prior Zenodo archive, https://doi.org/10.5281/zenodo.25590180, is explicitly pre-R10; an R10-specific Zenodo DOI has not yet been minted and must not be inferred from that earlier record.
- **Environment locks (separate responsibilities):**
  - Windows/general audit and plotting environment: `environment/requirements-lock.txt` (Python 3.13; CPU-side aggregation, plotting and consistency checks).
  - WSL GPU modelling environment: `environment/requirements-wsl-p0-ml-lock.txt` (Python 3.11.18, NumPy 2.4.6, pandas 3.1.2, SciPy 1.17.1, scikit-learn 1.9.1, XGBoost 3.4.2, PyTorch 2.5.1+cu121), used for P0-7 CUDA logistic refits and exact-fold P0-13 XGBoost reruns.
  - Broader dependency specifications remain in `environment/requirements.txt` and `environment/environment.yml`.
- **Reproduction entry point:** Documented in the repository README, which maps each workflow to its figures and tables; R10 canonical outputs and frozen legacy controls are labelled separately.
- **Key software:** PPanGGOLiN 2.3.3, minigraph, minimap2, MMseqs2, wgsim, XGBoost 3.4.2, LightGBM sensitivity code, scikit-learn 1.9.1, NumPy 2.4.6, pandas 3.1.2, SciPy 1.17.1, matplotlib and CUDA-accelerated PyTorch logistic fitting where indicated.

## 4. Ethics and oversight

- **Human participants:** None. The study uses publicly available, de-identified genomic and susceptibility data.
- **Animal subjects:** None.
- **Ethics approval:** No new ethical approval was required for secondary analysis of public, de-identified data.
- **Field-collected samples:** Not applicable.

## 5. Data and identifiers

- **Construction genomes:** 308 NCBI Assembly accessions in `data/accessions/construction_genomes_308.txt`.
- **Internal cohort IDs:** 9,412 BV-BRC genome IDs in `data/accessions/bvbrc_genome_ids_9412.txt`.
- **Cross-species IDs:** 355 *K. pneumoniae* and 400 *S. aureus* BV-BRC IDs in `data/accessions/`.
- **External cohort:** 762 BioSample accessions in `data/06_external/liverpool/accession_mapping.csv`.
- **Phenotype labels and matrices:** Provided as CSV/JSON in the repository and Source Data archive.
- **Simulated reads:** wgsim, 300,000 150-bp R1 reads per isolate at 1% error (~8.7-fold nominal depth). Real-read checks use the supplied raw FASTQ and are identified separately.

## 6. Statistical reporting

- **Primary metric:** Average precision (AP), the area under the precision–recall curve; AUPRC denotes the same quantity. R10 primary macro AP is computed from pooled out-of-fold predictions across 33 canonical endpoints (graph 0.799; MG1655 linear reference 0.577; paired difference +0.222). Macro AUROC and fixed-0.5 F1/balanced accuracy are secondary threshold metrics.
- **Uncertainty:** Endpoint-bootstrap percentile intervals for the primary paired difference (P0-7 aggregation and an independent 10,000-draw audit), within-drug R/S bootstrap intervals and lineage-cluster intervals. Legacy analyses use their originally specified isolate, ST, endpoint, drug-class and external bootstrap designs.
- **Multiplicity:** Tasks are not treated as independent replicates; descriptive and family-level statements are separated from interval-based inference.
- **Theoretical bounds:** The greedy \(1-1/e\) guarantee applies only to the node-coverage objective; predictive performance is evaluated empirically.

## 7. Method-specific reporting

- **Sequence data:** No new sequences were deposited; all sequences are public and identified by accession.
- **Clinical/phenotype data:** Public BV-BRC laboratory records and the University of Liverpool collection; label provenance and breakpoint version are stated in Methods.
- **Machine learning:** Splits, class weights, feature dimensions, hyperparameters and seeds are specified in Methods; the LightGBM configuration is reported as a sensitivity analysis.
- **Graph methods:** Construction-stage and prediction-stage topology are distinguished; learnable graph models are outside the tested scope and identified as such.

## 8. Authorship and contributions

- **Author contributions (CRediT):** Placeholder pending the final author list. Current draft: A.B. — conceptualization, methodology, software, formal analysis, writing (original draft); C.D. — supervision, interpretation, writing (review and editing). All authors approved the final manuscript.
- **Competing interests:** The authors declare no competing interests.
- **Funding:** [to be provided].
- **Acknowledgements:** Computational resources and software versions are listed in the Supplementary Information. Seedream 5.5 (Doubao image-generation service, ByteDance; December 2026) generated the raster schematic artwork for Fig. 1 from author-specified workflow content. The authors selected and reviewed the scientific components; manuscript text and tables provide authoritative definitions. The tool generated no numerical results or statistical conclusions.

## 9. Generative AI and image integrity

- **Text/code analysis:** Any general-purpose coding or language-model assistance was limited to implementation suggestions, text organization and audit scripts; all scientific choices, numerical outputs, citations and final wording were reviewed by the authors.
- **Generated images:** Seedream 5.5, accessed through Doubao (ByteDance) in December 2026, generated the raster schematic framework artwork for Fig. 1 from an author-specified workflow outline. The authors selected the depicted components and reviewed the figure against the implemented pipeline; textual methods and tables remain the authoritative source for definitions and numerical values. No model-generated microscopy, experimental image, clinical image or quantitative data plot is represented as an original observation.
- **Data integrity:** Numerical figures are generated from archived CSV/JSON/NPZ outputs; image generation was not used to create, modify or enhance experimental or quantitative results.
