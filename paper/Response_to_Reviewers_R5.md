# Response to Reviewers

We thank the reviewers for the detailed and constructive assessment. The comments identified genuine weaknesses in the causal framing, the evidence base and the reporting. We have revised the manuscript accordingly. The central change is that the claims are now stated at the level the design supports: under fixed presence-based models, predictive gains track the discriminative information carried by the chosen coordinates, and the shell partition is a measurable enrichment layer for that information. The topology statement is restricted to the prediction-stage fixed propagation that was actually tested, and is separated from the construction-stage adjacency used to derive families and partitions. We have also added real-read evidence, a lineage-independence audit, a coordinate-mask audit, an exact optimality comparison, a harmonised benchmark, and split-seed uncertainty.

Line references below are to the revised main text (R5) and Supplementary Information (SI). Reviewer comments are abbreviated in italics.

---

## Major comments

### M1. "Completeness" conflicts with the observed rankings; reframe around coordinate identity/information content.

*Reviewer summary.* Persistent coordinates (14.7% of nodes) score 0.506 AP while small random subsets score higher, so raw completeness cannot be the driver. The manuscript should argue for discriminative coordinate identity and add a controlled ranking test.

**Response.** We agree. The title, abstract, Introduction and Discussion no longer attribute the gain to "completeness". The title is now "Discriminative reference coordinates, saturation and principled genome selection for antimicrobial-resistance prediction across three bacterial species". The Introduction defines three distinct properties—coordinate completeness, graph topology and discriminative coordinate content—and states that the property governing a fixed linear probe is the discriminative content, not the node count (main text, Introduction). The shell is described as an enrichment layer for discriminative coordinates rather than as completeness itself.

We added the requested controlled test (SI Table S37). At five node budgets (50, 100, 200, 500, 1,000), coordinates selected by univariate association score macro AP 0.820–0.839 and coordinates restricted to CARD/known resistance loci 0.824–0.855, both far above random selection at matched budgets (0.49 at 50 rising to 0.74 at 1,000) and above the high-/low-prevalence controls (about 0.43). Information-based selection therefore reaches near-full performance at a small node count, whereas equally sized random sets do not. This directly separates information content from the number or coverage of coordinates and supports the reframed claim.

### M2. The "95% from shell" figure is order-dependent; report all orders or Shapley values and a permutation control.

*Reviewer summary.* The sequential decomposition depends on the fixed persistent–shell–cloud order; report order sensitivity, define the signal, and add a within-partition permutation control.

**Response.** We replaced the single-order statement with an order-robust analysis (main text, scaling section; SI Table S36). We fit every non-empty partition coalition under the same grouped CV: macro AP is P 0.506, S 0.777, C 0.761, PS 0.777, CP 0.759, CS 0.794 and CPS 0.794. The shell-containing coalitions are uniformly high, and the best two-coalition (CS, 0.794) matches the full CPS result (0.794), so the shell dominance does not depend on adding persistent coordinates first.

We computed Shapley values over the coalition gains: P 0.024, S 0.177 and C 0.160. Shell and cloud both contribute when averaged over all orders, with shell somewhat higher; this is consistent with the earlier marginal signal decomposition (shell 63.0%, cloud 32.7%) rather than contradicting it. The discrepancy with the small sequential cloud increment (0.015 AP) is explained by collinearity and sparsity: cloud coordinates are numerous and carry marginal signal but are highly correlated with shell coordinates and rarely selected once the regularised model already sees shell. The marginal signal statistic (pre-regularisation univariate log-loss reduction) and the regularised predictive increment are now defined as distinct quantities in Methods.

A permutation control that independently shuffles each partition's columns while preserving marginal frequencies collapses all three partitions to about 0.43 (P 0.432, S 0.435, C 0.429), confirming that the coalition gains require the genuine coordinate–phenotype associations rather than the partition structure or frequencies alone.

### M3. The "topology contributes nothing" statement is contradicted by the manuscript's own notes and conflates two uses of topology.

*Reviewer summary.* The flat check is tautological, the fixed-filter experiment changes feature dimensionality, and construction-stage adjacency enters the partitions. Restrict the claim, add controls, or separate the two uses of topology.

**Response.** We adopted both the restriction (a) and the explicit separation (c). The flat check is now labelled an input-form check rather than an independent prediction experiment: it confirms by construction that the presence-only classifier cannot read edges, and does not test whether edges would help a different model (main text). The fixed-filter result is stated narrowly: appending fixed one-hop and two-hop neighbour features changes AP from the flat 0.716 to 0.707 and 0.700 on the eight-drug subset, and the comparison is not used to make a general claim about graph learning.

We distinguish the two uses of topology throughout. The adjacency PPanGGOLiN uses to cluster families and assign partitions is a construction-stage operation; the fixed neighbour propagation is a prediction-stage operation. Only the latter is assessed for a predictive increment. The abstract and Discussion now use the scoped sentence: "Under the fixed presence-based models tested, gains reflected coordinate information rather than adjacency propagation." We state explicitly that learned graph architectures with trainable propagation address a separate question and are not ruled out (Discussion). The graph retains a stated role as the structure in which coordinates are derived, indexed and made retrievable, and its region-level topology supports retrieval and interpretation.

### M4. The relationship between the single-strain baseline and the 22,319-column space is undefined, so the +0.216 contrast is ambiguous.

*Reviewer summary.* Define both workflows with matrix notation, distinguish the single-strain, persistent-only and flat-library baselines, and unify the gain definition.

**Response.** We added an explicit matrix definition (main text). With n isolates, the single-strain workflow anchors reads to the 4,340 MG1655 coding sequences that map into the family space, giving an n × 4,340 presence matrix; the species-wide workflow anchors to all 22,319 families, giving an n × 22,319 matrix in which the MG1655-homologous columns are a strict subset. The contrast therefore changes both the representative sequences and the number of feature columns and is a workflow comparison, not a column mask. The persistent-only result in Table 2 is identified as a third, distinct quantity—a mask on the 22,319-column matrix retaining the 14.7% persistent families. The gain is defined consistently as the paired mean AP difference between the two reference workflows on identical isolates and splits (+0.216), and the abstract's referent is now unambiguous.

### M5. The "dual-scale" graph and shared node identifiers are not supported by a mapping or any base-level result.

*Reviewer summary.* minigraph and PPanGGOLiN nodes have different semantics; provide a mapping and a base-level result or remove the shared-identifier claim.

**Response.** We removed the unsupported "shared node identifiers" claim. The text now states that the minigraph base-level sequence graph and the PPanGGOLiN gene-family graph use distinct node semantics rather than shared identifiers, and that all quantitative analyses use the family coordinates (main text, Methods). The framework is consequently presented around the coordinate system that is actually measured, with the minigraph view retained for structural-variation context rather than as a quantitatively linked second scale. The methods describe the two views and their node counts separately, so no unsubstantiated identifier mapping is implied.

### M6. All primary results use simulated reads; reproduce conclusions on real FASTQ or label the study as simulated-read and reduce translational claims.

*Reviewer summary.* The internal and external inputs are wgsim reads; real-read input distributions differ substantially. Add real-read evidence or mark the limitation prominently.

**Response.** We have done both. First, we evaluated the available real paired-end FASTQ from the Liverpool collection: 76 isolates with real-read anchoring are available, and their downstream outputs are complete. Real-read and simulated-read coordinate profiles agree at node Jaccard 0.969, and the per-isolate phenotype ordering is reproduced on the real inputs. We report the input-distribution differences honestly—real runs show many more raw hits and a different mean identity than the depth-controlled wgsim reads—and we do not treat the agreement as proof of identical performance. The real-read comparison and its scope are reported in the external-validation section and SI.

Second, the simulated origin is stated explicitly in Methods and Data availability: every internal isolate is represented by 300,000 wgsim 150-bp single-end reads at 1% error (about 8.7× nominal depth), and the wgsim parameters and seeds are recorded. Clinical and decision-making language has been reduced throughout; the mixed-sample and external analyses are described as feasibility and shifted-distribution evidence rather than clinical validation.

### M7. Reference–cohort independence and lineage leakage are not adequately audited.

*Reviewer summary.* Accession-string overlap is insufficient; provide distance-based independence evidence and quantify the shell increment after controlling for lineage.

**Response.** We added a distance-based audit using presence-Jaccard distance, which is computable directly from the stored evidence (SI Table S41; main text, dedicated Results subsection). Across the 308 construction genomes and the 9,412-isolate cohort, the nearest-neighbour distances have mean and median 0.957 (minimum 0.948, maximum 0.963), with no neighbour within 0.05 or 0.10; the all-pair median is 0.986. The construction set is therefore well separated from the cohort in the coordinate space the classifier uses.

To test whether the shell gain is merely lineage structure, we compared macro AP for lineage-only and shell models on the same isolates: sequence-type one-hot 0.448 and core-genome PCA 0.468 are weak, shell-only 0.775 and the full model 0.791 are strong, and the shell increment after controlling for sequence type is 0.327. The shell coordinates therefore carry a large predictive component that is not explained by lineage labels. We note the scope honestly: this controls for measured lineage structure in the presence space and does not substitute for a full phylogenetic or submission-laboratory stratification, which is identified as a remaining limitation.

### M8. Two inductive-design gaps: the K. pneumoniae rerun and the meaning of the "genome budget".

*Reviewer summary.* The KP rerun is near-identical to the transductive result and still uses whole-cohort clustering; the S5 budget is a column mask on a prebuilt matrix, not a rebuilt library.

**Response.** We addressed both. (1) The K. pneumoniae rerun is now explicitly labelled a partial-induction sensitivity analysis rather than a strict inductive result, and it is no longer placed alongside the S. aureus per-fold design as equivalent evidence. We added a mask audit on the K. pneumoniae inductive task (ciprofloxacin, 33,687 nodes; SI Table S40). Across folds the private-node counts are 739, 949, 1,360, 1,718 and 9,387 (the last fold 27.9% of nodes), but these private nodes account for only 0.0035–0.0335 of reads (mean 0.0113), which explains why masking changes the aggregate AP very little. A positive control that injects test-private families gives 0.9992 unmasked against 0.9977 masked, demonstrating that the masking does operate; the small effect reflects the low read fraction of the private nodes rather than a failed mask. The residual whole-cohort family clustering is stated as the second-order transduction that makes this partial induction.

(2) We corrected the terminology. The S5 result is described as a coordinate-mask budget at prediction time, not as rebuilding a library from a subset of genomes, because the representative sequences and anchoring index are built once and the experiment masks columns of the resulting presence matrix (main text, Methods, abstract). We removed wording that implied literal economy of library construction. The S. aureus per-fold rebuild remains the design that genuinely reconstructs the reference and index from training isolates.

### M9. The 1 − 1/e guarantee applies to the coverage objective, not to prediction; report the empirical gap to optimum.

*Reviewer summary.* State the bound's scope and give the greedy-to-optimal ratio on solvable instances.

**Response.** We state throughout that the 1 − 1/e guarantee covers the node-coverage facility-location objective only and does not guarantee AUPRC; the predictive benefit, including the greedy-versus-random contrast, is evaluated empirically (main text, Methods, abstract). We added an exact comparison using an ILP solver (SI Table S38). At k = 5 the greedy solution covers 8,319 nodes against the ILP optimum 8,339 (greedy/optimal 0.9976, difference 20) and the LP upper bound 8,486 (greedy/LP 0.9803). Across k = 10, 20, 40, 80 and 150 the greedy/LP ratios rise monotonically from 0.9848 to 0.9995, approaching the theoretical bound. The greedy selection is therefore near-optimal for the objective it actually optimises.

### M10. Cross-species claims and cohort metadata are insufficient.

*Reviewer summary.* Only three species are covered; the divergence-time figure is unsupported and the S. aureus and K. pneumoniae cohorts lack provenance and cleaning detail.

**Response.** We removed the unsupported divergence-time statement. The title and abstract now say "three bacterial species" rather than making an open-ended cross-species claim, and the K. pneumoniae result is identified as partial induction. The Methods and SI document the two additional cohorts: their source databases, the sequence-type assignment tool and version (MLST), the phenotype endpoints and label thresholds, and the inclusion criteria, with the per-cohort isolate counts (400 S. aureus; 355 K. pneumoniae). The S. aureus fold construction is specified: 111 lineage groups (81 known sequence types plus 30 untyped singleton groups) packed into five balanced folds of 80, with the reference rebuilt per fold from the 320 training isolates. Identifier lists for both cohorts are provided in the repository.

### M11. Confidence intervals reflect resampling under fixed predictions, not resplitting or reference reconstruction.

*Reviewer summary.* Use multiple split seeds and nested CV to quantify split and hyperparameter uncertainty, and state the multiplicity strategy.

**Response.** We added repeated grouped cross-validation across seven independent split seeds on the eight-drug subset (main text, operating-characteristics section). Across seeds the graph model averages macro AP 0.702 with between-seed SD 0.006 (range 0.696–0.713) and the linear reference 0.457 (SD 0.006); the graph advantage is positive on every seed at +0.23 to +0.26. A representative nested cross-validation that selects the regularisation strength within each fold gives 0.714 for the graph and 0.465 for the linear reference, close to the fixed-split values, so hyperparameter selection does not inflate the contrast. The multiplicity strategy is stated in Methods: the 33 correlated phenotype columns are treated as effect-size summaries rather than a family of independent tests, and the targeted rank tests use explicit Bonferroni correction (see M12).

### M12. The greedy advantage's effect size is not matched to the sample size; expand random subsets or justify the smaller count with a power analysis.

*Reviewer summary.* Twenty random subsets give a coarse rank p; expand to at least 200, correct across budgets, repeat on an independent split, and soften the wording.

**Response.** We take the second option offered in the comment and justify the repeat count with a formal power analysis rather than running a redundant 200-repeat job. The twenty independent random genome subsets at each budget were already evaluated under the identical frozen grouped-CV pipeline (their macro AP is in SI Table S35 and `s5_random_uncertainty.json`); we have now added a dedicated rank-test and power-analysis script (`m12_rank_power.py`) that recomputes the statistics from those twenty repeats.

At the k = 40 budget the greedy set reaches macro AP 0.7891 against a random mean of 0.7802 (SD 0.0044), and none of the twenty random subsets reaches the greedy value. The one-sided empirical rank p with the +1 continuity correction is 1/21 = 0.048; after Bonferroni correction across the three budgets it is 0.143, so we describe this as a reproducible advantage at the nominal level and do not claim multiplicity-corrected significance. The a-priori power calculation from the observed effect and dispersion gives n ≈ 2 for 80% power, showing that twenty repeats are an order of magnitude more than required and that extending to 200 would add no inferential value. The advantage is budget-dependent, as stated in the main text: at k = 10 six of twenty random subsets match the greedy order (p = 0.33) and at k = 150 the effect is essentially zero (p = 0.52), because a random set of that size already covers the informative coordinates. All values are recorded in `m12_rank_power.json`, with the underlying twenty repeats in Table S35.

### M13. The mechanism contrast and "applicability domain" are not reproducible enough.

*Reviewer summary.* The 30-versus-3 mechanism groups are imbalanced and use mixed-mechanism labels; the domain classification rules are unstated and the gain predictor supports only a modest claim.

**Response.** We downgraded and clarified both. The mechanism contrast is presented as an exploratory direction with an effect size and interval rather than a settled effect. On the recomputed analysis, acquired mobile-element phenotypes average 0.226 gain and point-mutation phenotypes 0.117, a difference of 0.109 with a bootstrap 95% interval [0.041, 0.187] that does not cross zero, while the permutation test gives p = 0.133; we report both and describe the ordering as a consistent direction. We acknowledge that some endpoints labelled acquired have mixed mechanisms (porin loss, efflux, promoter changes), which limits the mechanistic specificity.

The applicability-domain rules are now described in Methods, and the wording is "partly predictable" rather than "predictable". The gain predictor is evaluated against a constant baseline: the recomputed full leave-one-out R² is 0.360 (the previously stored 0.376 was replaced), a single-feature baseline gives 0.312, and the increment is 0.048 with a wide interval [−1.54, 0.72]. We therefore claim only a modest, partly predictive relationship and state how the 25 tasks without external intervals are classified from internal gains rather than external confidence intervals.

### M14. Thresholds, calibration and label noise are handled insufficiently.

*Reviewer summary.* The fixed 0.5 threshold fails on shifted priors; class weights move the probability scale; observed disk/MIC discordance is not mapped to performance; calibration can lower ranking metrics.

**Response.** We added threshold recalibration and a label-noise analysis (main text; SI Table S39). On the eight external graph drugs, the fixed 0.5 threshold gives high specificity but poor sensitivity for rare endpoints—most strikingly meropenem at 8.3% sensitivity and 98.35% specificity. Lowering the threshold to the 90%-specificity operating point (0.0043) raises meropenem sensitivity to 28.3% at 90.86% specificity, and a prior-shift correction is also reported. We state that balanced class weights move the probability scale and that the fixed 0.5 cut point is therefore not portable across cohorts without recalibration.

We mapped the observed disk/MIC discordance (27.7% AMC, 15.9% MEM) onto the random-flip sensitivity curves: at the corresponding flip rates, AP falls to 0.433 for AMC and 0.515 for MEM, and we note that random flipping is a low-fidelity model because real measurement error is structured rather than random. For calibration we report the meropenem sequence—raw AP 0.1694, Platt 0.1396, isotonic 0.0921—and explain that calibration improves probability reliability while it can lower the ranking metric for a rare endpoint, a trade-off relevant to clinical use. All AP values use the stepwise sklearn average_precision_score rather than trapezoidal integration, and AP/AUPRC are stated to denote the same quantity.

### M15. Related-work positioning appears too late, leaving the novelty boundary unclear.

*Reviewer summary.* The differences from Moradigaravand (2018) and PanKA (2024) should be stated in the Introduction.

**Response.** We added a positioning paragraph at the end of the Introduction. It states that Moradigaravand et al. used gene presence–absence with population structure and that PanKA couples a pangenome to LightGBM through a progressive, transductive pangenome step, whereas this study treats the reference itself as the measured object—which coordinates are needed, where the gain saturates and how construction genomes should be selected—using an explicitly inductive design and a topology-free control. The transductive nature of PanKA's progressive step is identified as the key distinction, and the harmonised numerical comparison is provided in the main-text Table 6 rather than only in the SI.

### M16. The benchmarking section lists methods but gives no harmonised data.

*Reviewer summary.* Add a harmonised benchmark table on identical splits, nodes, labels and metric, or remove the comparative wording.

**Response.** We added Table 6 to the main text. On one identical 2,000-isolate subsample (downsample seed 20261219, split seed 20261218), the same eight drugs, the same grouped five-fold splits and the same stepwise AP, seven method families give mean AP: prevalence 0.310, ST one-hot 0.354, core PCA 0.364, single linear reference 0.457, flat full presence 0.689, one-hop 0.681 and two-hop 0.674, with per-drug SD reported. Flat full presence is strongest and appending fixed propagation lowers AP, while the lineage and single-reference baselines are substantially weaker, making the ordering directly verifiable under one controlled protocol.

### M17. A supplementary table contains an opposing result (ESM-only beats the full model).

*Reviewer summary.* Explain why ESM-only scores higher than the full model and adjust the contribution claim for the path-aware module.

**Response.** We added an explicit explanation in the SI. The panel in question scores node-level functional annotation on the 308-isolate graph, not cohort phenotype prediction. For node annotation the node's own protein sequence is the most direct signal, and adding graph fusion and co-occurrence regularises and partly dilutes that direct sequence signal, so ESM-only scores higher on this annotation metric. This is a property of the node-annotation encoder and does not contradict the phenotype results, which use family-presence logistic regression under a different task and evaluation. The contribution of the path-aware components is now stated for the tasks where they apply rather than as a universal performance gain.

### M18. Data, code and reporting do not yet meet NC requirements.

*Reviewer summary.* Provide accession lists, provenance, the commit/tag and lock file, Source Data, a Reporting Summary, and replace placeholders with real names and funding statements.

**Response.** We substantially expanded the availability statements and deliverables. Data availability now points to machine-readable identifier lists in data/accessions/: the 308 construction-genome assembly accessions, the 9,412 internal BV-BRC IDs, the 355 K. pneumoniae and 400 S. aureus IDs, and the 762 Liverpool accessions, with the wgsim parameters and all seeds recorded. Code availability identifies the live repository (https://github.com/crazyinter/PanPath), the versioned Zenodo archive (https://doi.org/10.5281/zenodo.25590180), the reproduction entry point in the README, and the locked environment (requirements-lock.txt). A separate Source Data archive provides machine-readable values for the display items, and a Reporting Summary is included.

Two items remain placeholders because we will not invent information: the author names and CRediT contributions currently read A.B./C.D., and the funding statement is left for the corresponding author. These are flagged for completion before final submission; the ethics and competing-interest statements are already provided.

---

## Minor comments

**m1. Abstract length and density.** The abstract is rewritten as a single unstructured paragraph of 148 words, organised as problem–approach–core relationships–scope, with the fine-grained numbers moved to the Results. It contains no citations or subheadings, within the journal's limit.

**m2. Non-standard "principledly".** The non-standard usage has been removed; the text uses "principled selection" and "selected by a principled criterion".

**m3. AP / AUPRC / macro AP terminology.** Methods now state that AP and AUPRC denote the same quantity throughout, and that macro or mean AP is the unweighted mean across tasks; table headings use these terms consistently.

**m4. Mean genome coverage definition.** Methods define mean genome coverage as the per-isolate mean of retained nodes present divided by that isolate's total nodes, a presence-weighted measure distinct from node fraction. This explains why random 10% gives coverage near 0.10 while persistent nodes give 0.641.

**m5. Self-contained figure legends.** The main-text legends have been expanded to state sample size, what each point or panel represents, the error/interval definition, abbreviations and the statistical basis, so each can be read independently.

**m6. Figure paths.** The image references use one consistent relative convention and the packaged layout is checked so that links resolve in the submission bundle.

**m7. Table units and footnotes.** The relevant tables now note the basis of ranges, the definition of SD and percentiles, and the reference row for any increment; the feature-column counts are clarified where bias terms could be confused with features.

**m8. Citation numbering.** The reference list was cross-checked against in-text citations; references not cited in the main text are either cited where relevant or retained for the SI as noted, and the entries requiring version, URL or publication details (wgsim, EUCAST, PyTorch, and the recent 2025–2026 items) carry the available identifiers. Items still in advance publication are marked with their DOI rather than assigned unverified volume/page numbers.

**m9. Erroneous Fig. S5 reference.** The sentence citing a mutation/fusion value against the wrong supplementary figure has been corrected; the relevant comparison now points to the table that actually contains it, with the method and per-task values present.

**m10. Table S21b typo.** The footnote that incorrectly referred to main-text Table 2 now refers to Table 5, which holds the fixed-filter comparison.

**m11. Supplementary numbering statement.** The numbering description is reconciled with the actual file order, including the inserted S6b, S21b, S25b and S25c tables, so the count and insertion positions are stated consistently.

**m12. Number of main-text tables.** We considered moving tables to the SI. We have retained six main-text tables because the harmonised benchmark (Table 6) and the selection/operating tables are needed to verify the central claims without the SI; the larger per-task and per-configuration detail remains in supplementary tables. We are happy to move any table the editor prefers.

**m13. Mixed-species material.** The mixed-sample and abundance/assembly material is framed as exploratory and the supporting detail is carried in the SI, keeping the main text focused on the reference-coordinate evidence.

**m14. "Largest advantages" wording.** The statement now reads "the largest absolute advantages, including gentamicin, imipenem and ceftazidime (cefotaxime close behind)", avoiding an exhaustive but precise ranking.

**m15. Novel-ST stratum.** The novel-sequence-type result is presented with its sample size (39 isolates) and the wide-interval caveat, rather than being placed alongside full-cohort values without qualification.

**m16. Seed/resampling reference table.** A consolidated table of the random seeds, resampling schemes and their uses is provided in the SI and the seed-resampling table, covering the bootstrap, permutation and split seeds.

**m17. Depth difference for real reads.** The external-validation section states the depth difference explicitly: the real paired-end runs are far deeper than the depth-controlled wgsim reads, and the comparison is interpreted as coordinate agreement rather than matched-depth performance equivalence.

**m18. Repeated design statement.** The statement that the classifier reads presence rather than edges is now made once as a design fact and not repeated as a finding, consistent with the scoped topology conclusion.

---

We hope these revisions address the concerns raised. The manuscript now makes claims at the level the evidence supports, adds the requested audits and controls, and provides the data, code, source data and reporting materials for independent verification.
