# Response to the R9 pre-submission reviews — PanPath R10

**Manuscript:** Discriminative pangenome coordinates for bacterial resistance prediction across reference and validation designs  
**Version:** R10 canonical-label revision  
**Date:** 2026-12-28

We thank both reviewers for the detailed consistency, statistics, provenance and reproducibility audit. We selected **option C**: the strict canonical-label analysis is now the single R10 primary benchmark. The original spelling-preserving matrix and its folds remain available only as a frozen legacy protocol for the pre-specified mechanism, scaling, partition, budget, propagation and dimension controls. This removes the previous mixed use of canonical and frozen-matrix headline numbers.

All R10 numerical statements below were regenerated or independently audited from saved outputs. Machine checks for reference order, main-figure/table coverage and Supplementary-item coverage pass in `R10_crossref_check.json`.

---

## 1. Primary analysis and label accounting

### 1.1 Canonical benchmark is now used consistently

The R10 abstract, Results opening, Table 1, Fig. 2, Methods, Reporting Summary, Cover Letter and Supplementary Notes now use the same denominator and estimator:

- **9,412 isolates**
- **91,037 endpoint–isolate pairs**
- **33 canonical endpoints**
- macro average precision **0.7990** for the species-wide family library versus **0.5773** for the MG1655 single-strain workflow
- paired difference **+0.2217**
- P0-7 endpoint-bootstrap 95% interval **[+0.1827, +0.2635]**; an independent 10,000-draw audit gave **[+0.1831, +0.2614]**
- **33/33** endpoints had positive paired differences
- macro AUROC **0.8504 versus 0.6865**
- fixed-0.5 macro F1 **0.7476 versus 0.5710**
- fixed-0.5 macro balanced accuracy **0.7726 versus 0.6355**

The fixed-0.5 metrics are explicitly described as pooled out-of-fold threshold summaries under class-balanced training weights, not as prevalence-calibrated clinical operating characteristics.

**Locations:** Abstract; Results “Canonical primary benchmark”; Table 1; Fig. 2; Methods “AST harmonization and R10 primary benchmark”; Supplementary Table S48; `r10_primary_canonical/`.

### 1.2 The label funnel now distinguishes records, keys, pairs and isolates

The manuscript and Supplementary Information report the complete unit-resolved funnel:

1. 266,659 raw AST records;
2. 154,075 records without a binary phenotype;
3. 4,069 intermediate/other results;
4. 13 ambiguous drug-binary records;
5. 108,502 parseable binary records;
6. 103,214 canonical genome–drug keys considered;
7. 158 hard R/S conflicts;
8. 103,056 strict non-conflicting canonical keys;
9. 103,164 keys under majority voting as a separate sensitivity policy;
10. 91,037 retained endpoint–isolate pairs from 9,412 isolates and 33 endpoints after the minimum-class-size filter.

The legacy frozen matrix is separately identified as **90,185 pairs over 9,412 isolates**, with its original drug spellings, endpoint columns and folds. Its earlier binary-group accounting (103,094 groups over 9,413 isolates) is retained only to reconcile historical outputs.

Combination endpoints are not described as duplicate labels: beta-lactam/inhibitor combinations and trimethoprim/sulfamethoxazole remain distinct biological endpoints. Related monotherapies and combination drugs are nevertheless handled by endpoint- and drug-class-level resampling rather than treated as independent biological replicates.

**Locations:** Results label audit; Methods; Supplementary Tables S42 and S48; `label_audit/canonical_clean_pairs_strict.csv`, `canonical_conflicts.csv`, `drug_name_mapping.csv`, `p0_1_label_funnel.json`.

---

## 2. Exact-fold model comparison

### 2.1 P0-13 was rerun against the saved P0-7 fold vectors

The review correctly identified that identical seeds and grouping algorithms do not prove identical fold assignments. The initial P0-13 implementation regenerated folds and therefore did not use the P0-7 assignments. We:

1. archived both earlier XGBoost result sets without deleting them;
2. modified `p0_13_xgb_same_protocol.py` to load `rows`, `y` and `fold` directly from each saved P0-7 graph prediction NPZ;
3. verified row order, labels and fold vectors before fitting;
4. reran all graph and linear XGBoost models in WSL with XGBoost 3.4.2 and GPU acceleration;
5. wrote a fold-alignment audit covering all 33 endpoints.

The final audit reports exact agreement for 33 LR graph/linear comparisons and 66 LR/XGB comparisons, with maximum best-relabel mismatch count **0**.

Final same-fold results are:

- XGBoost graph macro AP: **0.8736**
- XGBoost linear macro AP: **0.6331**
- LR graph macro AP: **0.7990**
- LR linear macro AP: **0.5773**
- XGB graph − LR graph: **+0.0746**, endpoint interval **[+0.0568, +0.0958]**, 33/33 positive
- XGB graph − XGB linear: **+0.2406**, interval **[+0.1986, +0.2845]**, 33/33 positive
- XGB graph − LR linear: **+0.2964**, interval **[+0.2483, +0.3503]**

Within-drug lineage-cluster intervals for XGB graph minus LR graph crossed zero for **kanamycin** and **nalidixic acid**. All within-drug lineage intervals for XGB graph minus XGB linear were positive.

**Locations:** Results model-class comparison; Methods P0-13; Supplementary Table S55; Supplementary Note N5; `p0_13_same_protocol_baselines_r10_lrfold/`; `r10_fold_alignment_audit.json`.

---

## 3. Dimension matching, reference budgets and partition attribution

### 3.1 Single models are separated from 20-model ensembles

Supplementary Table S43 and Note N2 now distinguish:

- random 4,128-column single-model mean AP: **0.7481 ± 0.0153**;
- corresponding 20-model ensemble AP: **0.7894**;
- partition/frequency-matched single-model mean AP: **0.6649 ± 0.0176**;
- matched ensemble AP: **0.7050**;
- complete-matrix AP: **0.79346**.

The small ensemble-level differences are no longer attributed to an individual 4,128-column model. “Matched” is defined as dimension-, partition- and frequency-matched random sampling, not deterministic one-to-one homology matching to MG1655 coordinates.

### 3.2 Reference-budget conclusions retain their uncertainty

P0-5 values are reported by construction budget: k=10/40/150/308 gave macro AP **0.7699/0.7865/0.7861/0.7908**. The k=40 minus k=308 difference was **−0.0043** with interval **[−0.0086, −0.00006]**. We do not claim statistical equivalence or universal efficiency superiority; k=308 is explicitly identified as the earlier simulation batch.

P0-6 reports the fixed-order shell share together with resampling and Shapley attribution:

- legacy fixed-order k=308 shell share: **94.7%**;
- greedy k=40: approximately **69.8%**;
- five random k=40 references: approximately **64.9%** with SD **6.4 percentage points**;
- Shapley persistent/shell/cloud allocations: **0.024/0.177/0.160**.

The 94.7% value is therefore described as order-dependent rather than a unique causal partition contribution.

### 3.3 Fold-local selection is separated from historical ranking

P0-8 fold-local ANOVA selection at k=100 achieved macro AP **0.8388**, versus **0.7935** for the same-solver all-node model (**+0.0453**; interval **[+0.0287, +0.0627]**). The fixed k grid is explicitly not a nested deployment selector.

The historical univariate/known-AMR ranking table is retained only as a **descriptive cohort-wide ranking audit** because we did not find sufficient provenance to certify it as fold-local nested selection. The reproducible fold-local result is P0-8/S49.

---

## 4. Cross-species and graph-control corrections

### 4.1 Klebsiella grouping units are stated correctly

The strict P0-12 fold file contains 355 isolates: 333 isolates in **105 known ST groups** and **22 ST-missing isolates pooled into one sensitivity group**, for **106 grouping units**. The manuscript no longer calls these “106 known STs” or implies 22 independent singleton groups.

Strict fold-specific reconstruction produced macro persistent+shell AP **0.8593** versus persistent-only **0.6387** (**+0.2206**; endpoint interval **[+0.1711, +0.2727]**; 10/10 positive). Fold 2’s lower cloud count is reported as construction variation without an unsupported biological explanation.

The older cohort-wide KP masking analysis is labelled a prediction-time masking sanity check, not strict inductive evidence and not proof that test genomes had no influence on the shared pangenome.

### 4.2 Figure 5c and Fig. S11 use protocol-specific captions

The shared three-species figure now has distinct protocol labels:

- *E. coli*: frozen-label P0-10 conditional partition comparison;
- *S. aureus*: fold-specific reconstruction, 8 endpoints;
- *K. pneumoniae*: strict P0-12 fold-specific reconstruction, 10 endpoints.

The panels support directional replication, not equal drug counts, encodings, fold implementations, interval units or cross-species effect-size rankings.

### 4.3 S41 distance overflow was independently recomputed

The historical sparse multiplication used an integer dtype that could wrap when an intersection exceeded its representable range. We wrote `r10_recompute_s41_distance.py` using floating-point sparse products and 64-bit intersections.

For 308 construction genomes versus 9,412 cohort genomes, the corrected nearest-gene-content distance distribution is:

- mean **0.1768**
- median **0.1722**
- minimum **0.1041**
- maximum **0.3058**
- 5th–95th percentile **0.1219–0.2424**
- all-pair median **0.3472**
- pairs within 0.05/0.10: **0/0**
- maximum intersection **4,781**

The old 0.957/0.957/0.948 values are marked superseded. This metric is a gene-content distance proxy, not genome identity. Only about 4,261 isolates had a matching BioSample path; the remaining 5,151 cannot be identity-verified by that route.

### 4.4 Propagation and topology claims remain bounded

P0-11 tested one fixed binary one-hop smoothing operator. Direct, true-propagated and rewired macro AP were **0.7935/0.7845/0.7980**, with nonzero matrix counts of **47.7M/93.1M/145.9M**. Because density was not matched, the result does not isolate topology from matrix density and does not test GNNs, attention or learned edge weights.

---

## 5. Real-read case study, thresholds and units

The title no longer foregrounds “read depths”; it now refers to reference and validation designs.

The MEM analysis is explicitly an enriched case-control ranking study, not a consecutive-patient diagnostic trial. Units are stated as **read pairs**: C28/SRR34729538 had 167,064,933 source pairs and was deterministically sampled to 300,000 target pairs. P0-4c is a count-thinning/single-background perturbation, not raw-FASTQ competitive alignment, physical DNA mixing, host-DNA dilution or multi-cohort clinical validation.

For MEM667 (667 isolates; 120 R, 547 S):

- binary graph/linear AP **0.4126/0.2254**, Δ **+0.1871**, isolate interval **[+0.1320, +0.2489]**;
- log-count graph/linear AP **0.5527/0.2277**, Δ **+0.3250**, interval **[+0.2459, +0.3969]**;
- default-0.5 graph sensitivity was **0.075** binary and **0.208** log-count;
- locked high-sensitivity PPV remained approximately **0.23**.

We also separated the C28 attribution. On the common 666-isolate denominator, the repaired scoring/input version already produced approximately **0.4126** graph AP before C28 was added; MEM667 was **0.412557**. Thus MEM666-to-MEM667 is not a one-isolate C28 effect. Pooled AP and bootstrap-mean AP are reported as different estimators.

---

## 6. Coverage, matrix dimensions and figure consistency

Four coverage concepts are now separately named:

1. static visible node-space coverage: **82.6%/18.4%**;
2. read-derived partition coverage, including cloud **74.08% versus 0.12%**;
3. simulated-read overall node coverage on seven comparison genomes: **99.48%/84.37%**;
4. isolate-level masked genome coverage in Table 2: **0.641/0.924/1.000**.

The MG1655 dimension flow is stated as 4,340 mapped CDS, 4,128 retained presence columns and padding to the 22,319-column family space where required. Active features, raw CDS counts, padded width and nonzero matrix entries are no longer used interchangeably.

Fig. 2 was regenerated from the canonical per-endpoint CSV as the stated diagonal scatter plot. Figure captions for Fig. 5, Fig. S5 and Fig. S11 were corrected. Remaining historical figures are explicitly tied to their frozen protocols.

---

## 7. Statistical language and Supplementary cleanup

- Endpoint, isolate, lineage-cluster, drug-class and reference-replicate intervals are named by resampling unit.
- The acquired-determinant versus chromosomal-mutation comparison (permutation \(p=0.133\)) is called descriptive, not proof of a mechanism-class difference.
- Heterogeneity-model \(R^2\) values are labelled by estimator and validation design.
- Internal-only tasks are marked “not externally evaluated”; “moderate” is not presented as calibrated deployment probability.
- “No clear difference detected” replaces claims of exact equivalence where intervals cross zero.
- Historical revision notes and inconsistent old-value annotations were removed from the active SI tables.
- “Linear” was clarified throughout as the MG1655 single-strain linear reference workflow.
- Supplementary Notes are indexed as N1–N11 and updated for canonical labels, ensemble aggregation, exact-fold XGBoost, S41, KP grouping and MEM attribution.

The R10 manuscript has 55 references. The first-citation order check passes as 1–55. Main Figures 1–6, Tables 1–4, 60 SI table labels and 12 SI figure labels are defined and cited. R9 metadata auditing remains applicable because R10 did not add references; software/dataset/standard entries that are poorly matched by title-similarity APIs require manual metadata interpretation rather than automatic deletion.

---

## 8. Reporting Summary, Source Data and code

The Reporting Summary was updated for the R10 title, dual label accounting, 91,037-pair primary benchmark, KP grouping units, XGBoost version, bootstrap units, threshold limitations and enriched case-control design.

The R10 Source Data archive overlays the verified R9 archive and adds:

- R10 manuscript, SI, Notes, Cover Letter and Reporting Summary;
- canonical per-endpoint metrics, summary and fold audit;
- corrected S41 distance audit;
- canonical LR outputs and OOF predictions;
- exact-fold P0-13 XGBoost outputs and predictions;
- strict label mapping, conflicts and funnel files;
- selected P0-12 KP and MEM667/C28 summary files.

Superseded fold-mismatch XGBoost prediction directories are retained locally for provenance but excluded from the clean R10 Source Data overlay. The code archive includes the new R10 audit/package scripts and the corrected P0-13 fold-alignment implementation.

---

## 9. Items deliberately not overclaimed

The following were not converted into completed experiments without new computation:

- harmonized KMA/ARIBA/CARD-RGI/PanKA-style external-method benchmark under identical folds;
- construction-genome bootstrap over the 308 reference genomes;
- MG1655 padding/convergence diagnostic grid;
- deployment prior-shift AUPRC and structured label-noise modelling;
- splitting the 22 ST-missing KP isolates into 22 independent singleton folds and rerunning P0-12.

These remain appropriate future controls or sensitivity analyses. The current manuscript states their scope rather than implying they were performed.

Author names, affiliations, ORCID, correspondence details, funding, CRediT contributions, acknowledgements and Zenodo author metadata remain intentionally as placeholders because they were not supplied and must not be inferred. The prior Zenodo DOI remains an archive of the earlier version; an R10 DOI will be added only after a new version is deposited.
