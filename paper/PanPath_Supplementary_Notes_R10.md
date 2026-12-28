# PanPath Supplementary Notes: scope, neutral controls and boundary analyses (R10)

> This document collects detailed neutral, negative and scope-limiting results that support interpretation of the main R10 text. It does not replace the quantitative Supplementary Tables; each section points to the corresponding table, figure or machine-readable output. The main text retains only limitations that are necessary to avoid overstating clinical, causal or methodological conclusions.
>
> **R10 protocol hierarchy.** The primary performance benchmark is the strict canonical-label P0-7 analysis: 9,412 isolates, 91,037 endpoint–isolate pairs, 33 endpoints and regenerated lineage-grouped folds. The original 90,185-pair spelling-preserving matrix and its folds remain the frozen legacy protocol for scaling, partition, reference-budget, propagation, threshold and dimension controls. Numerical results from these two protocols should not be pooled as a single cross-validation run.

## N1. Interpretation hierarchy

Three quantities are reported separately:

1. **Coordinate coverage**: whether a family, representative sequence or read-derived node is present in a reference.
2. **Reference organization**: persistent, shell and cloud partition labels, family clustering, adjacency and representative-selection rules.
3. **Predictive information**: whether retained coordinates improve out-of-fold average precision under a specified model and split.

A pangenome graph can affect the first two quantities during construction even when the downstream phenotype classifier consumes only binary family-presence columns. Therefore, construction-stage graph structure and prediction-stage message passing are not interchangeable claims.

## N2. Workflow-level and dimensional controls

The primary comparison changes several components together: family definitions, representative sequences, mapping ambiguity, coordinate number and regularization burden. The matched-dimensional analyses narrow but do not eliminate this identification boundary.

- Training-prevalence and global-prevalence matched controls remained below the species-wide representation at 4,464 columns: differences were **+0.1693** and **+0.1943**.
- The reported random 4,128-column contrast (**+0.0041**; hierarchical drug-within-ST interval crossed zero) uses probability aggregation across 20 subset models and is not a single-model mean. Individual random subsets averaged **0.7481** AP (SD **0.0153**), whereas the 20-model aggregate reached **0.7894**.
- A deterministic MG1655-coordinate-matched aggregated subset retained a larger difference (**+0.0885**), but mapping and family construction still differed; partition/frequency-matched individual models averaged **0.6649** and their aggregate **0.7050**.

**Interpretation:** coordinate count and prevalence structure explain part of the contrast; coordinate alignment and reference organization retain additional empirical signal under the tested fixed models. These are workflow-level benchmark effects, not a pure causal effect of biological completeness.

**Evidence:** Supplementary Tables S43 and S48; `p0_2_3_dimension_prevalence/`, `p0_2_within_fold_selection/`, `p0_3_dimension_controls/`, `p0_7_canonical_retrain/` and `r10_primary_canonical/`.

## N3. Partition attribution, collinearity and mechanism

The 94.7% shell share is conditional on the fixed persistent→shell→cloud accumulation order and the legacy k=308 simulation batch. It is not an order-invariant causal fraction.

- Shapley allocation assigned substantial value to both accessory blocks: persistent **0.024**, shell **0.177**, cloud **0.160**.
- Shell and cloud burden scores were correlated across isolates (median Spearman \(\rho=0.422\)); their out-of-fold predictions were also correlated (median \(\rho=0.714\)).
- Conditional increments were small and positive: cloud after persistent+shell **+0.0174**; shell after persistent+cloud **+0.0347**.
- The acquired-determinant versus mutation-task comparison contained only three chromosomal mutation endpoints. Its label-permutation value was \(p=0.133\), so it is exploratory rather than a robust mechanism test.
- The leave-one-task-out gain-heterogeneity model had a wide bootstrap \(R^2\) interval (approximately **−1.54 to 0.72**) and is not a validated applicability-domain predictor.

**Evidence:** Supplementary Tables S28–S31, S36 and S50.

## N4. Reference-selection and construction uncertainty

The greedy facility-location result has a theorem only for monotone submodular node coverage:

\[
F(S)=\sum_n \mathbb{1}[\exists g\in S:n\in g].
\]

The \(1-1/e\) guarantee does not apply to AP, AUROC, clinical utility or downstream phenotype accuracy.

- At \(k=40\), the coordinate mask gave a nominal rank result against 20 random masks (\(p=0.0476\)); after correction across \(k=10,40,150\), it was not multiplicity-confirmed (\(p_{\mathrm{Bonferroni}}=0.143\)).
- True rebuilt references at \(k=10,40,150\) gave macro AP **0.7699, 0.7865 and 0.7861**, versus **0.7908** for \(k=308\). The k=308 comparator used the legacy simulation batch, so small k=40/150 differences combine budget and simulation-batch effects.
- Five independent random k=40 rebuilds had mean all-partition AP **0.7814** (SD **0.0043**). Random-minus-greedy all-partition AP was **−0.0051** with an interval including zero (**[−0.0118, +0.0004]**).
- Construction variability was quantified only for selected k=40 references, not for every budget, species or construction-genome bootstrap.

**Evidence:** Supplementary Tables S32, S35, S38, S46 and S47; `p0_5_true_reference_budget/` and `p0_6_reference_resampling/`.

## N5. Fold-local feature selection and model class

Fold-local ANOVA selection is leakage-controlled for outer-test labels, but the fixed k grid is not a nested deployment selector.

- At k=100, selected graph features gave macro AP **0.8388** versus **0.7935** for the same-solver all-node model (**+0.0453**; endpoint interval **[+0.0287, +0.0627]**; 27/33 positive).
- P0-13 used a fixed XGBoost configuration without nested hyperparameter tuning and the exact saved P0-7 fold vectors. XGBoost graph AP was **0.8736**, compared with **0.7990** for graph logistic regression and **0.6331** for XGBoost on linear coordinates.
- XGBoost graph minus logistic graph was **+0.0746** (endpoint interval **[+0.0568,+0.0958]**; 33/33 positive); within-drug lineage intervals crossed zero for kanamycin and nalidixic acid. The XGBoost graph-minus-linear contrast was **+0.2406** (**[+0.1986,+0.2845]**), and all within-drug lineage intervals for that contrast were positive.

**Interpretation:** nonlinear interactions improve prediction on this matrix and the coordinate effect is not specific to logistic regression. This does not establish optimal tree performance and does not replace tuned LightGBM/XGBoost, KMA/ARIBA, CARD/RGI or PanKA-style benchmarks under identical samples, folds and metrics.

**Evidence:** Supplementary Tables S49 and S55; `p0_8_fold_selection/` and `p0_13_same_protocol_baselines/`.

## N6. Propagation and topology scope

The topology experiment tested one fixed binary one-hop smoothing operator, not learned graph models.

- Direct, true one-hop and degree-preserving rewired macro AP were **0.7935**, **0.7845** and **0.7980**.
- True propagation was below direct presence by **−0.0090** and below rewired propagation by **−0.0135**.
- Propagated matrices had different nonzero densities: **47.7 million** direct, **93.1 million** true-propagated and **145.9 million** rewired entries. Thus the true-versus-rewired comparison is not density-matched.

These results do not test message-passing neural networks, attention, learned edge weights, topology regularization or density-matched propagation nulls. Construction-stage PPanGGOLiN adjacency remains part of family and partition inference.

**Evidence:** Supplementary Table S52; `p0_11_propagation_control/`.

## N7. Label, metadata and generalization boundaries

The AST audit separated raw records, parseable binary labels, canonical genome–drug keys and the frozen modeling matrix.

- From 266,659 raw records, 108,502 binary records were parseable; canonical resolution considered 103,214 genome–drug keys, excluded 158 hard same-key R/S conflicts and retained 103,056 strict non-conflicting keys. Majority voting retained 103,164 keys as a sensitivity policy.
- R10 designates P0-7 as the primary benchmark: 9,412 isolates, **91,037** endpoint–isolate pairs, 33 endpoints and regenerated folds; macro graph/linear AP was **0.7990/0.5773**. The frozen 90,185-pair spelling-preserving matrix retains its original folds for exact reproduction of legacy mechanistic controls.
- Drug-combination endpoints are not duplicate labels: beta-lactam/inhibitor combinations and trimethoprim/sulfamethoxazole are distinct biological combinations. Mechanistically related drugs were additionally handled by endpoint and broad-class resampling.
- The retained metadata did not contain true submitting laboratory or specimen collection year. `date_inserted` is a database-load timestamp. Missing testing-standard and method fields prevent laboratory, assay-generation or temporal holdout claims.

### Protocol and solver batch index

The following point estimates must not be pooled as repeated runs of one cross-validation protocol:

| Batch | Samples and labels | Folds / solver | Representative macro AP |
|---|---|---|---|
| Original frozen primary matrix | 90,185 pairs; 9,412 isolates; original 33 spellings | Frozen ST folds; scikit-learn LR | graph 0.79055; linear 0.57495; Δ +0.21560 |
| P0-2/P0-3 same-solver refit | Same frozen matrix | Frozen folds; CUDA L-BFGS | graph 0.79346; linear 0.57282; Δ +0.22064 |
| P0-5 k=308 rebuilt-reference comparator | Frozen endpoints; legacy simulated-read batch | Legacy folds and simulation batch | graph 0.79077 |
| **R10 P0-7 canonical primary** | **91,037 pairs; 9,412 isolates; 33 canonical endpoints** | **Regenerated ST folds; CUDA L-BFGS** | **graph 0.79902; linear 0.57730; Δ +0.22173** |
| P0-8 fixed-grid fold-local ANOVA, k=100 | Frozen P0-2/P0-3 matrix | Outer fold-local selection; CUDA LR | graph 0.83881; all-node comparator 0.79346 |
| P0-13 exact-fold XGBoost | Same canonical rows/labels as P0-7 | Exact saved P0-7 folds; XGBoost 3.4.2 | XGB graph 0.87365; XGB linear 0.63306; LR values as P0-7 |

P0-5 reduced-reference budgets k=10/40/150 gave 0.76994/0.78646/0.78612; k=308 remains a legacy simulation-batch comparator. P0-13 XGB graph minus LR graph was +0.07463 and XGB graph minus XGB linear was +0.24059 under endpoint bootstrap.

**Evidence:** Supplementary Tables S42, S43, S46, S48, S49, S54 and S55; `r10_primary_canonical/`, `p0_2_3_dimension_prevalence/`, `p0_5_budget_rebuild/`, `p0_7_canonical_retrain/` and `p0_13_same_protocol_baselines_r10_lrfold/` in the R10 overlay.

## N8. Real-read depth, threshold and clinical-validation limits

The Liverpool/MEM analyses are phenotype-enriched case-control ranking studies, not consecutive-patient diagnostic trials.

- For MEM666, graph/linear AP was **0.4074/0.2257** using frozen presence models; the binary corrected and log-count analyses gave **0.4080/0.2251** and **0.5653/0.2266**.
- At the default 0.5 threshold, graph sensitivity was low (**0.075** binary; **0.208** log-count in MEM667). Locked high-sensitivity thresholds improved sensitivity but retained low PPV (approximately **0.23**).
- C28/SRR34729538 was repaired after the frozen MEM666 analysis and reported separately as MEM667 (n=667; 120 R, 547 S). On the common 666-isolate denominator, the repaired scoring/input version already yielded approximately 0.4126 graph AP before C28 was added; the MEM666-to-MEM667 change therefore combines implementation/input-batch repair with the added isolate and is not a C28-only effect. It does not overwrite MEM666 or the P0-4c grid.
- Pooled AP and bootstrap-mean AP are different estimators; cluster-bootstrap means and intervals are retained separately from pooled point estimates.
- P0-4c depth/background perturbations thinned assigned counts and added counts from one weakly mapping stool sample. They did not rerun raw-FASTQ alignment competition, physical DNA mixing, host-DNA dilution or multi-cohort metagenomic validation.
- External specificity-targeted thresholds selected using external labels are oracle operating points, not deployable calibration.

**Evidence:** Supplementary Tables S39, S44, S45 and S53; `p0_4_real_depth/`, `p0_4b_mem667_c28/`, and `p0_4c_depth_background_mem666_binaryfix/`.

## N9. Cross-species induction and earlier KP audit

P0-12 is the strict fold-specific *K. pneumoniae* reference rebuild used for the matched Fig. 5c comparison.

- The 355 genomes formed 105 known ST groups plus one pooled group of 22 ST-missing isolates (106 grouping units); five lineage-disjoint folds each used 284 training genomes for PPanGGOLiN clustering, partition, representative CDS selection and indexing.
- Macro persistent+shell AP was **0.8593** versus persistent-only **0.6387** (**+0.2206**; endpoint CI **[+0.1711, +0.2727]**; 10/10 endpoints positive).
- Fold 2 had fewer total families because its cloud count was lower; persistent and shell counts remained similar. This descriptive construction variation should not be interpreted as a biological difference without further sampling.

The earlier KP analysis clustered all 355 genomes once and masked test-private families only at prediction. It is retained as a leakage/mask-activity audit, not as strict inductive evidence or as the matched Fig. 5c estimator.

**Evidence:** Supplementary Tables S30, S40 and S54; `p0_12_kp_strict/`.

## N10. External benchmark scope

The harmonized table compares simple baselines and module-level variants under identical internal samples, folds and AP definitions. It is not a unified benchmark of KMA, ARIBA, CARD/RGI, tuned LightGBM/XGBoost, PanKA or all external pangenome systems. Literature values generated under different cohorts, labels, splits and metrics are retained for positioning only and are not pooled with same-protocol estimates.

**Evidence:** Main Table 4; Supplementary Tables S7, S15–S17, S19, S24–S25 and S55.

## N11. Reproducibility scope

All intervals are tied to their stated resampling unit: isolate, known-ST cluster, explicitly labelled missing-ST sensitivity grouping, paired drug endpoint, broad drug class or reference construction replicate. They are not interchangeable. Bootstrap seeds, fold seeds, software versions and output manifests are recorded in the corresponding JSON files and Supplementary Table S56.

The R10 CUDA logistic and XGBoost reruns used WSL `panpath-ml`: Python 3.11.18, NumPy 2.4.6, pandas 3.1.2, SciPy 1.17.1, scikit-learn 1.9.1, XGBoost 3.4.2 and PyTorch 2.5.1+cu121. General Windows audit/plotting used the separate Python 3.13 lock. The exact-fold P0-13 predictions and fold audit are in `r10_overlay/p0_13_same_protocol_baselines_r10_lrfold/` and `r10_primary_canonical/r10_fold_alignment_audit.json`.
