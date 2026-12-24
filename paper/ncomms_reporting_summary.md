# Reporting Summary — Nature Communications

**Manuscript title:** Discriminative reference coordinates, saturation and principled genome selection for antimicrobial-resistance prediction across three bacterial species

This summary mirrors the Nature Portfolio Reporting Summary. Items that do not apply to this computational, secondary-data study are marked "Not applicable". Corresponding-author and author-identity fields remain placeholders pending the final author list.

## 1. Corresponding author and correspondence

- **Corresponding author:** [to be provided]
- **Contact e-mail:** [to be provided]
- **Materials and correspondence requests:** No new biological materials were generated. All data are public and identified by the accession lists in `data/accessions/`.

## 2. Study design

- **Study type:** Retrospective computational study using public genomic and phenotypic data; no new wet-lab experiments, human participants or animal subjects.
- **Sample size:**
  - Internal *Escherichia coli*: 9,412 isolates, 33 phenotype tasks, 90,185 labelled isolate–drug pairs.
  - *Staphylococcus aureus*: 400 isolates, 111 sequence-type groups (81 known STs plus 30 untyped singleton groups).
  - *Klebsiella pneumoniae*: 355 isolates, ten tasks.
  - External University of Liverpool: 762 isolates; eight directly interpreted disk-diffusion drugs.
- **Data exclusions:** Endpoints with fewer than 100 resistant or 100 susceptible isolates were excluded, defining the 33 internal tasks (cleaning funnel 266,659 → 103,094 → 90,185 labelled pairs). Intermediate labels were removed before binary analysis; the MIC intermediate band and ATU were removed under EUCAST v15.0.
- **Replication:** All stochastic steps use fixed seeds. Internal results use sequence-type-grouped five-fold cross-validation; multi-seed and resampling controls are reported in the Supplementary Information and the seed/resampling table.
- **Randomization:** Not applicable (no allocation of experimental units); random node subsets and random genome subsets use seeded pseudo-random streams.
- **Blinding:** Not applicable (computational analysis of existing records).

## 3. Software and code

- **Code repository:** https://github.com/crazyinter/PanPath (MIT licence).
- **Archived version:** Zenodo, https://doi.org/10.5281/zenodo.25590180.
- **Environment lock:** `environment/requirements-lock.txt` (Python 3.13.16, pinned versions); dependency specification in `environment/requirements.txt` and `environment/environment.yml`.
- **Reproduction entry point:** Documented in the repository README, which maps each workflow to its figures and tables.
- **Key software:** PPanGGOLiN 2.3.3, minigraph, minimap2, MMseqs2, wgsim, LightGBM, scikit-learn, NumPy, pandas, SciPy, matplotlib.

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

- **Primary metric:** Average precision (AP), the area under the precision–recall curve; AUPRC denotes the same quantity. Macro AP is the unweighted mean across tasks.
- **Uncertainty:** Paired bootstrap percentile intervals (800 per-task draws; 2,000 internal and 5,000 external ST-group draws), with one-sided resampling proportions reported alongside.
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
- **Acknowledgements:** Computational resources and software are listed in the Supplementary Information.
