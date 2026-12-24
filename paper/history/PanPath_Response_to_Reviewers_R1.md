# Response to Reviewers

We thank the reviewer for the close reading and the quantitative audit. The central concern is well founded: the main phenotype model receives family-presence features and a logistic regression that does not use edges, so the measured gain cannot be attributed to graph topology. We have repositioned the study around reference breadth, corrected every numerical inconsistency identified in the report, added a same-endpoint comparison, and audited the reference–cohort overlap. The manuscript has been retitled and rewritten accordingly.

The revised main text is **PanPath_正文_EN_R1.md**; the revised supplement is **PanPath_Supplementary_EN.md**. New audit scripts and reports are listed under each point and are included in the released repository.

---

## Comment 1 — Which step produces the model gain

**Reviewer point.** Move the equivalence of the two reference encodings to the start of Results; separate library construction, the main prediction and the topology experiment; add a same-endpoint comparison; and describe the second-species analysis as an independent within-species repetition rather than cross-species transfer.

**Response.** We agree and have restructured the study around this distinction.

1. *Equivalent inputs placed first.* The first Results subsection now shows that the graph and a flat, edge-free library produce the same presence matrix over the full cohort: 9,412 isolates × 22,319 families = 210,066,428 entries with zero element-wise differences (Table 1; Supplementary Table S18).
2. *Library vs prediction vs topology separated.* The pangenome graph is described as the structure in which families were derived and coordinates kept traceable; the phenotype model is explicitly a logistic regression on node-presence indicators with no edge use; topology is tested independently through fixed one- and two-hop graph filters (Table 2).
3. *Same-endpoint comparison added.* We added Table S24 covering Moradigaravand et al. (2018) and PanKA (2024), stating the inputs each method observes and reporting operating-point metrics rather than curve areas.
4. *Second species reworded.* The *K. pneumoniae* analysis is now titled "Independent repetition in a second species," with a separately built graph and grouped CV; because the reference definitions differ, effect sizes across the two species are not compared directly.

The title and abstract now state the reference-breadth question rather than a graph-topology claim.

---

## Comment 2 — Reconcile samples, labels and aggregate counts

**Reviewer point.** Freeze the cleaning funnel before rewriting; resolve the four numerical discrepancies; number drug entities and data columns separately; and document the S4 recomputation.

**Response.** We agree. The cleaning funnel and every flagged number have been recomputed from source.

1. *Cleaning funnel.* From 266,659 raw laboratory records, removing missing, intermediate/other and hard R/S conflicts gives 103,094 binary pairs over 9,412 isolates. Selecting endpoints with at least 100 resistant and 100 susceptible isolates gives 33 antibiotic columns and 90,185 labelled pairs; 12,909 pairs on 50 unselected drugs are excluded. The full funnel is documented in `audit_ast_flow.py` and `docs/audit_ast_funnel.md`.
2. *S1 sample count.* The levofloxacin n was corrected from 950 to 959; the 33 n values now sum to 90,185.
3. *S4 partition frequencies.* The shell and cloud frequencies were wrong. The measured frequencies are persistent 0.994, shell 0.204 and cloud 0.008; the weighted family count is about 4,604, consistent with the roughly 4,766 genes per isolate (the difference reflects multi-copy genes). See `audit_partition_frequency.py`.
4. *S20 mislabelled columns.* The two columns labelled AUPRC were in fact AUROC values. Table S20 now reports both metrics separately: graph mean AUROC 0.862 / AUPRC 0.851 versus linear 0.662 / 0.638. The main-text Table 12 values (0.851 / 0.638) are the correct AUPRC.
5. *Drug entities vs columns.* The two amoxicillin/clavulanic acid spellings (n = 4,406 and n = 345, zero overlapping isolates, no label conflict) were verified as the same drug under US/UK spelling and merged into one entity (n = 4,751), giving 32 distinct drugs across 33 columns. Amikacin is a *K. pneumoniae* endpoint and is not among the 33 E. coli columns, so the claim that all ten KP antibiotics overlap has been removed.

---

## Comment 3 — Which isolates the external validation actually covers

**Reviewer point.** Distinguish the source collection size, the number of IDs with phenotypes and the number actually evaluated; rebuild the sample flow; and re-mark the ST stratification.

**Response.** We agree and report the strata as they stand.

1. *Sample flow.* The Liverpool DataCat collection contains 762 isolates; 736 unique genome_ids have usable phenotypes; 735 remain after excluding one isolate whose disk results were all intermediate/NA. The cohort was selected by phenotype with rare phenotypes over-sampled, so it supports relative performance under a shifted distribution rather than prevalence in a consecutive population.
2. *Per-antibiotic denominators.* The eight disk endpoints have different effective denominators (e.g. AMC 724, AMP 719, ETP 697), and the external R proportions and internal S1 proportions are reported separately rather than added as independent isolates.
3. *ST stratification.* Re-running MLST shows 696 typed isolates share an ST with the training set, 40 belong to a novel type and 26 are untyped. On the novel-type stratum the expanded library still reaches AUPRC 0.774, so the advantage is not merely recognition of familiar clones. See `stratified_external_validation.py` and `analyze_st_overlap.py`.

---

## Comment 4 — Concordance between the two susceptibility methods

**Reviewer point.** Test relative ranking and disk–MIC agreement separately; correct the EUCAST terminology; and revise the wording of the eight MIC-only endpoints.

**Response.** We agree; the EUCAST terminology has been corrected and the two label types are kept separate.

1. *I vs ATU.* Under EUCAST v15.0, "I" (susceptible, increased exposure) is a true susceptibility category, whereas the area of technical uncertainty (ATU) is explicitly not a susceptibility category. The 130 records previously grouped as ATU split into 123 intermediate-band records (FEP 44, CAZ 69, MEM 10) and 7 genuine ATU records (CIP MIC = 0.5). See `reclassify_i_vs_atu.py`.
2. *Disk–MIC discordance.* Excluding I/ATU, the same-isolate discordance rates are AMC 27.7% (n = 444), CIP 3.8% (n = 681), GEN 8.0% (n = 528) and MEM 15.9% (n = 636). The AMC and MEM asymmetries point in opposite directions; this is a comparison of two reference labels, not a model error.
3. *Chloramphenicol.* The v15.0 Enterobacterales table gives chloramphenicol only an annotation and screening cut-off, not a routine clinical breakpoint; the 8/8 clinical result has been withdrawn and recomputed.
4. *Wording.* The eight MIC-only outcomes are now called "eight endpoints interpreted under MIC," converted under EUCAST v15.0 and treated as a secondary, breakpoint-version-dependent analysis; they are not counted as a second independent external validation.

---

## Comment 5 — Statistical inference and clinical performance

**Reviewer point.** Map each difference, interval and test to one scientific question; explain how the S21 interval and q are produced; avoid counting the same information as independent evidence; and state whether average precision or trapezoidal PR area is used.

**Response.** We agree and have separated the two inference procedures.

1. *Two procedures in distinct columns.* The 800 paired bootstrap resamples (seed 20261220) provide the percentile interval and an empirical two-sided p with a floor of 1/800 = 0.00125; the analytic Wilcoxon p and BH-adjusted q are reported separately because they test a different null (signed rank of paired OOF scores, large-sample normal approximation). Underflowed analytic values are shown as below machine precision rather than zero. Table S21 now uses these distinct columns.
2. *Empirical results.* The empirical p is below 0.05 for 32/33 AUPRC comparisons and all 33 AUROC comparisons; the only non-significant AUPRC comparison is the smallest column (amoxycillin_clavulanic_acid, n = 345), whose interval spans zero. The four non-significant Wilcoxon q values reflect the different null, not conflicting evidence.
3. *No independent replication claim.* The 33 endpoints share isolates and are described as a related family of comparisons, not 33 independent experiments; fixed-threshold paired differences are the primary estimand.
4. *PR convention.* Precision–recall areas use the stepwise average-precision definition; the trapezoidal interpolation differs by at most 0.0047 and does not change the conclusions.
5. *Fixed-threshold operating point.* At the 0.5 threshold the median balanced accuracy is 0.778 (sensitivity 0.775, specificity 0.878), with full confusion counts in the supplement. See `freeze_oof_probabilities.py` and `fixed_threshold_and_empirical_p.py`.

---

## Comment 6 — Mixed-sample evidence supports feasibility only

**Reviewer point.** Withdraw the 5% clinical reliability boundary; clarify what the 18/18 unit represents; redefine the "true value" of species attribution; and report the feasibility of the constrained equations.

**Response.** We agree and have repositioned the mixed-sample work as exploratory.

1. *No clinical threshold.* The fixed 5% boundary has been removed; the 4.71% condition is reported as an objective proportion (4.80% estimated, 2 correct of 12 reads) rather than a pass at a clinical rule. No fixed abundance threshold is claimed.
2. *18/18 unit.* The 18/18 is three proportions × six drugs, not 18 independent clinical samples; the 18 arithmetic checks are not treated as independent validation.
3. *Node "true value."* The nine background species define panel-specific nodes; node-level recall is reported with the correct scope (COA above 0.97; DLE 0.52–0.75). The wording is changed from "complete community resistome" to "community resistance-related signals reachable by the reference library."
4. *Constrained attribution.* The bounded resource-allocation problem and the handling of unhit reads, infeasible samples and constraint residuals are reported, with the KKT closed form and multiplier bisection stated in Methods.

---

## Comment 7 — Internal/external validation and causal wording

**Reviewer point.** Audit the overlap among training, library construction and evaluation; keep the node-level consistency check distinct from phenotype accuracy; present the fusion benefit and cost together; and change causal/synergy/dose wording to observational associations.

**Response.** We agree.

1. *Overlap audit.* The reference–cohort overlap is quantified in Table S25: 0 of the 308 construction genomes occur inside the 9,412 CV cohort, confirming a frozen independent reference rather than a transductive setting. 133 construction genomes exist elsewhere in BV-BRC but are outside the CV cohort. See `verify_reference_independence.py`.
2. *Real-read boundary.* The 76-isolate real-vs-wgsim node Jaccard is 0.969; node-level consistency is stated separately from phenotype accuracy, and the roughly 13-fold input-depth difference is reported.
3. *Fusion cost shown.* For ciprofloxacin the fusion raises AUROC to 0.984 and AUPRC to 0.970 while F1 moves from 0.945 to 0.936; the paired difference and the fixed-threshold cost are presented together.
4. *Observational wording.* "Causal," "synergy" and "dose effect" are changed to observational associations; the mutation-count–resistance gradient (Spearman 0.888) is presented as a cohort association, with no treatment-threshold or combination-therapy inference.

---

## Comment 8 — Itemised figure, method and reference corrections

**Reviewer point.** Correct the misleading display items; fix the three method statements; tighten the argumentation line; and resolve the citation checks.

**Response.** We have applied the corrections.

1. *Coverage and depth.* The 84.37%/99.48% holdout coverage and the 74.08% cloud coverage are stated with the node definitions; the erroneous "16-fold" depth is corrected to about 8.7-fold (45.0 Mb over the mean 5.191-Mb genome).
2. *Focal loss direction.* The text states the standard form correctly: focal loss down-weights the well-classified (easy) examples and concentrates learning on hard, rare-label examples.
3. *Argumentation line.* The abstract is compressed to about 150 words, the main text retains 6 figures and 2 tables, and the redundant comparison tables are merged.
4. *Citation checks.* Reference 2 is correctly Gautreaux et al. (PPanGGOLiN); reference 23 is now the BV-BRC Nucleic Acids Research article (51, D678–D689); the "all verified" and "last five years" blanket statements in Table S7 are removed, and the simulated-genotype 99.9% value is no longer presented as a real clinical accuracy.

---

## Comment 9 — How to rewrite and resubmit

**Reviewer point.** Resolve the result-changing problems first; state whether the manuscript can be sent for review; and present the recommended title, abstract framing and reproducibility conditions.

**Response.** We have adopted the recommended framing.

1. *Repositioned manuscript.* The title is now "Reference breadth and graph topology in pangenome-based prediction of antimicrobial resistance in Escherichia coli," and the abstract opens with the reference-breadth question and reports only audited results.
2. *Scope.* The main claims are the reference-breadth gain over MG1655 (mean AUPRC +0.216), the absence of a topology contribution under equivalent inputs and fixed smoothing, and an exploratory mixed-sample feasibility study; clinical deployment is not claimed.
3. *Reproducibility.* The audit scripts, frozen OOF probabilities, confusion matrices, bootstrap intervals and the cleaning funnel are released with the repository and mapped in the README to the display items they reproduce. Author names, the GitHub organisation and the Zenodo DOI remain placeholders to be completed before submission.

---

## Summary of new scripts and reports

| Item | Purpose |
|---|---|
| audit_ast_flow.py / docs/audit_ast_funnel.md | Full data-cleaning funnel |
| audit_partition_frequency.py | Partition frequencies and weighted count |
| audit_coverage_depth.py | Nominal sequencing depth |
| reclassify_i_vs_atu.py | I-band vs ATU separation |
| audit_external_consistency.py | Disk–MIC same-isolate concordance |
| freeze_oof_probabilities.py | Frozen per-isolate OOF probabilities |
| fixed_threshold_and_empirical_p.py | Fixed-threshold confusion and empirical p |
| verify_reference_independence.py | Reference–cohort overlap audit |
| docs/audit_statistical_inference.md | Inference procedure reconciliation |
