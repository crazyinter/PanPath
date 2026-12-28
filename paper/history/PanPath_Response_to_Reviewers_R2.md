# Response to Reviewers (R2)

We thank the reviewer for the second-round audit. The report is correct on every
point it raises. The retained result is a measured one: under the recorded
samples and grouping, the expanded species-wide family library reaches a mean
out-of-fold average precision of 0.79055 against 0.57495 for MG1655, an
equal-weight paired difference of 0.216. We have removed the claims that
treated a copied matrix as an independent measurement and that mislabelled a
one-sided resampling count as a two-sided test, and we have completed every
correction promised in the previous round.

The revised main text is **PanPath_正文_EN_R1.md**; the revised supplement is
**PanPath_Supplementary_EN.md**. The released repository is version 0.2.0 and
the reproducibility data artifacts are listed in a dedicated manifest. Item
numbers below follow the nine points in the second-round report.

---

## Comment 1 — Attribution of the gain

**Reviewer point.** Delete the narrative that treats the copied matrix as an
independent validation; rewrite Table 1 around the actual inputs; and describe
the second-species analysis as an internal comparison under the cohort-wide
construction matrix.

**Response.** We agree and have made these changes.

1. *Two hundred million cell claim removed.* The abstract no longer reports
   "210,066,428 entries with zero difference." It now states that the
   classifier used family presence as its input and did not use graph edges.
2. *Flat check repositioned.* The flat representation is now described as an
   input-form check. The audit script derives the flat matrix from the same
   family calls (`xflat = xg.copy()`), so it verifies the form of the input
   rather than constituting an independent prediction experiment.
3. *Table 1 rebuilt as two rows.* The table now reports MG1655 (4,340 mapped
   CDS; AUROC 0.681, AUPRC 0.575, F1 0.563) and the expanded species-wide
   family library (22,319 families; 0.845, 0.791, 0.739). The two counts are
   different kinds of quantity, and the difference between the rows is the
   overall difference between two reference workflows, not an isolated topology
   effect.
4. *Second species reworded.* The *K. pneumoniae* analysis is now an internal
   within-species comparison under the cohort-wide construction matrix, not an
   independent rebuilt pipeline.

Location: Results subsection "The phenotype classifier reads family presence,
not edges"; Table 1; Supplementary Table S18.

---

## Comment 2 — Denominators and metrics

**Reviewer point.** Distinguish the 9,413 filtered isolates from the 9,412
evaluated; reconcile the two AMC columns; and account for the 23 cells in
Supplementary Table S1 that differ from the frozen predictions.

**Response.** We agree.

1. *Cleaning funnel.* From 266,659 raw records, removing missing, intermediate
   and conflicting entries gives 103,094 R/S pairs over 9,412 isolates;
   selecting endpoints with at least 100 resistant and 100 susceptible gives 33
   columns and 90,185 labelled pairs.
2. *Two AMC columns.* The two spellings are separate prediction columns
   (n = 4,406 and n = 345) with zero isolate overlap; they are one drug across
   33 columns and 32 distinct drugs. The external disk result applies to the
   large column and the MIC result to the small column.
3. *S1 reconciliation.* The 23/66 cells in Table S1 that differ from the frozen
   out-of-fold arrays are reported with their located differences; the
   discrepancies do not change the ordering but are documented so the frozen
   arrays remain the authoritative reference.

Location: Methods "Data and evaluation protocol"; Supplementary Tables S1 and
S18.

---

## Comment 3 — External cohort

**Reviewer point.** Write the four denominators into the main text and Table
S18, and state that the novel-ST analysis covers 39 isolates.

**Response.** We agree and have stated every denominator separately.

1. *Four denominators.* The collection contains 762 isolates; 736 have genome
   sequence and 736 have phenotype records; 735 remain evaluable after one
   isolate with all-intermediate or missing disk results is excluded.
2. *ST partition.* At collection the 736 sequenced isolates are 696 shared ST,
   40 novel ST and 26 untyped; among the 735 evaluable isolates the counts are
   673, 39 and 23.
3. *Novel stratum.* The novel-ST stratum covers 39 isolates, with 31–39
   isolates per antibiotic and as few as three in one class; mean AUPRC is
   0.774 against 0.635 and is presented as exploratory.
4. *Input source.* External phenotype predictions use reads simulated from the
   assembled external sequences; the 76 isolates with real raw reads quantify
   input agreement only.

Location: Results "External validation in an enriched single-centre cohort";
Supplementary Table S18.

---

## Comment 4 — Phenotype interpretation

**Reviewer point.** Tables 1 and S14 still used the old version; synchronise
the withdrawal of the unsupported chloramphenicol judgement.

**Response.** We agree and have corrected the supplement.

1. *Chloramphenicol removed.* All chloramphenicol rows are deleted from the
   breakpoint, count and validation tables: EUCAST v15.0 provides no routine
   clinical breakpoint for chloramphenicol in *E. coli*, so the retained result
   cannot support a conventional clinical call.
2. *I-band and ATU separated.* The single "ATU removed" column is split into an
   intermediate band (FEP 44, CAZ 69, MEM 10) and a technical-uncertainty area
   (CIP 7), with a precedence rule that prevents double counting.
3. *Row-deletion sensitivity.* After removing chloramphenicol the seven-row
   arithmetic mean is 0.8265 against 0.6323; this is a deletion sensitivity
   calculation and does not replace the main-text mean.
4. *Same-isolate overlap.* The paired disk–MIC overlap table is added
   (AMC 444/27.7%, CIP 681/3.8%, GEN 528/8.0%, MEM 636/15.9%, with the two
   directions reported separately).

Location: Supplementary Table S14.

---

## Comment 5 — Inference and thresholds

**Reviewer point.** Correct the misnamed two-sided p value; separate value
tests from the AP comparison; and replace Figure 4 to show fixed-threshold
performance.

**Response.** We agree.

1. *Bootstrap intervals as primary.* The 800-resample paired bootstrap (seed
   20261220) percentile 95% intervals are the primary inferential quantity.
   The AUPRC interval lies above zero for 32 of 33 columns; the smallest
   column (n = 345) has [−0.017, 0.111] crossing zero, and all 33 AUROC
   intervals are positive.
2. *One-sided count correctly named.* The non-positive-difference count is
   reported as a one-sided proportion, not a two-sided test: 1/801 for 32
   columns and 62/801 (0.0774) for the smallest column. The Wilcoxon
   signed-rank columns and the Benjamini–Hochberg description are deleted from
   the main table and methods.
3. *Figure 4 replaced.* The new figure shows fixed-threshold sensitivity,
   balanced accuracy and specificity across all 33 columns (median balanced
   accuracy 0.778, sensitivity 0.775, specificity 0.878).
4. *Cohort-level interval.* Resampling the 1,010 sequence-type units for 2,000
   draws (seed 20261222) gives a mean AUPRC-difference interval of
   [+0.1970, +0.2380], reflecting between-group sampling under fixed
   predictions only.

Location: Results "Fixed-threshold operating characteristics and inference";
Methods "Statistical analysis"; Figure 4.

---

## Comment 6 — Mixed samples

**Reviewer point.** Resolve the conflict between Figures S3–S4 and Tables
S5–S6; correct the R48 unit; and provide the infeasibility, missed-read and
residual values for the constraint method or withdraw the sentence.

**Response.** We agree.

1. *Two denominators distinguished.* The 29/30 result is the wgsim mock-community
   value (DLE 29/30, COA 28/30); the 23/30 result is the real-read spike-in
   total across the five non-zero proportions. They are reported separately and
   no longer mixed.
2. *R48 unit corrected.* The 0.0471 row is six judgements on one spike-in
   condition, not an isolate-level rate; the unsupported "2/12 reads" wording
   is removed.
3. *Constraint diagnostics added.* The constrained allocation projects the
   target onto the feasible box, so none of seven problems is infeasible; two
   high-abundance conditions hit the upper bound with residuals of 633,607
   (19.91%) and 261,741 reads (16.43%), and the negative control correctly
   assigns 2,154 nodes (113,140 reads) zero to the target.

Location: Supplementary Tables S5, S6 and S6b.

---

## Comment 7 — Independence and causality

**Reviewer point.** Add the match-coverage rate to Table S25; retain the design
basis for Figure 2; and remove the external extrapolation for the second
species.

**Response.** We agree.

1. *Match states reported.* Of 9,412 isolates, 4,261 have a non-empty BioSample
   (no intersection found among matchable records), 4,322 have a genome id but
   no BioSample and 829 have no genome id in this index; 5,151 cannot be
   cleared through this key.
2. *Scope of the independence claim.* The zero intersection between the 308
   construction genomes and the cross-validation BioSamples applies to the
   *E. coli* internal reference; it is not broadened into a claim that every
   sample is confirmed independent.
3. *Second species.* The *K. pneumoniae* comparison is transductive and
   within-species, with no independent-repetition or cross-species-transfer
   claim and no direct effect-size comparison with *E. coli*.

Location: Supplementary Table S25; Results "Within-species comparison in a
second species."

---

## Comment 8 — Figures, citations and release

**Reviewer point.** Remove residual citations to deleted main tables; correct
reference 2, the burden statement, figure captions and the S12C task name.

**Response.** We agree.

1. *Reference 2 corrected.* The title is now "PPanGGOLiN: depicting microbial
   diversity via a partitioned pangenome graph," matching the published record.
2. *Burden statement.* The text now associates 4.95 million deaths with
   bacterial resistance, of which 1.27 million are directly attributable, with
   "more" removed.
3. *Figure captions.* Figure 2 no longer carries a partition description the
   figure does not show; Figure 4 is the fixed-threshold figure.
4. *S12C renamed.* The focal-versus-BCE comparison is now titled as a node
   annotation loss on the 308-isolate graph, not a full-cohort phenotype loss.
5. *Time-window blanket removed.* The "last five years" summary is replaced with
   "a panel of established and contemporary methods," and residual citations to
   deleted main Tables 6–8 are cleared.

Location: References; Introduction; figure captions; Supplementary Table S12.

---

## Comment 9 — Re-submission and archiving

**Reviewer point.** State where the code package and the result archive live;
reconcile declarations with files; and repair the missing module and version
number.

**Response.** We agree.

1. *Quick-start imports fixed.* The README now imports `build_pangenome_data`
   from `panpath.data` and `PanPathEncoder` from `panpath.models.encoder`, both
   verified by an import smoke test; the non-existent `load_pyg_graph` and
   `RPGAT` references are removed.
2. *Module confirmed.* The `panpath.data` package and its exports are present,
   so the `build_pyg_data_308.py` dependency resolves correctly.
3. *Version consistency.* `pyproject.toml` and the package are version 0.2.0.
4. *Data artifact manifest.* `docs/data_artifacts_manifest.md` lists every frozen
   prediction, confusion matrix, bootstrap interval and diagnostic, with array
   fields, the manuscript items each supports and either the Zenodo archive or
   the regenerating workflow.
5. *Release.* The changes are committed and the repository is re-archived as
   `PanPath-v0.2.0.zip`, containing 173 tracked files with no temporary files.

Location: README; `docs/data_artifacts_manifest.md`; release archive.

---

## Summary of the retained claim

The evidence now supports a single, narrowly stated conclusion. Across 33
recorded phenotype tasks, expanding the reference from one strain to 22,319
species-wide families raises mean average precision by 0.216, with a
cohort-level 95% interval of [+0.197, +0.238]. The classifier reads family
presence and does not use edges, fixed neighbourhood features do not increase
average precision, and the gain is therefore a reference-breadth effect rather
than a graph-topology benefit. The mixed-sample clinical claim remains
explicitly unvalidated.
