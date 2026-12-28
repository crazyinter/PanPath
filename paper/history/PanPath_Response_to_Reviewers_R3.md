# Response to Reviewers (R3)

We thank the reviewer for the third-round audit. We accept the central
diagnosis and have taken the first of the two routes offered in the report: the
main conclusion is now framed strictly as a retrospective comparison of two
reference workflows under one fixed protocol, rather than as an attribution of
the gain to reference breadth with topology ruled out. The positive result is
retained. On the same 9,412 isolates and the same folds, the expanded
species-wide family workflow reaches a mean out-of-fold average precision of
0.79055 against 0.57495 for the MG1655 workflow, an equal-weight paired
difference of +0.2156 (reported as +0.216). Every strong-attribution statement
identified in the report has been replaced with language describing the joint
difference between two workflows that change representative sequences, family
mapping and feature representation together.

The revised main text is **PanPath_正文_EN_R1.md**; the revised supplement is
**PanPath_Supplementary_EN.md** (Supplementary Tables S1–S27, including S6b,
S21b and S25b). We independently recomputed every number rather than copying
the report's figures; our values match the reviewer's to the reported
precision. The points below follow the structure of the R3 report.

---

## Point 1 — The first priority: resolve the attribution of the gain

**Reviewer point.** If the claim is narrowed to a comparison of two reference
workflows, no new experiment is needed; if the gain is attributed to reference
breadth, a matched control separating breadth from representative-sequence
choice, mapping rules and feature representation is required. Adding seeds or
enlarging the comparison cannot resolve the attribution.

**Response.** We take the workflow-comparison route and have removed the
strong attribution throughout.

1. *Title and framing.* The manuscript is retitled "Pangenome and
   single-reference workflows for genomic antimicrobial-resistance prediction
   in *Escherichia coli*: a harmonised comparison". The abstract, introduction
   and discussion now describe a harmonised comparison of two workflows.
2. *No isolation of breadth.* The abstract ends by stating that the comparison
   "does not isolate reference breadth from other differences between the
   workflows." The introduction states the same point explicitly, and the
   opening discussion paragraph attributes the difference to the joint change
   in representative sequences, family mapping and feature representation.
3. *The classifier not using edges is stated precisely.* The main classifier
   reads family presence and its direct input contains no edges; we no longer
   present this as evidence that topology cannot contribute, or that the entire
   difference is a breadth effect.
4. *Cross-species wording corrected.* The *K. pneumoniae* analysis is reported
   only as a same-direction within-species comparison; we no longer compare the
   magnitude of the gain across species as if it were an independent
   replication.

Location: title; Abstract; Introduction; Discussion first paragraph; second
species subsection.

---

## Point 2 — The second priority: convert Table 2 into a defensible uncertainty analysis

**Reviewer point.** The decomposition file stores task-level summaries with no
per-isolate predictions for the hop branches, so the eight related tasks
cannot be treated as eight independent replicates and cannot support
per-isolate paired intervals. Report the limited descriptive result with
per-task differences and intervals where available.

**Response.** We agree and have rebuilt this section.

1. *New Supplementary Table S21b.* We report the per-task paired difference in
   average precision for each of the eight tasks. The one-hop paired
   differences range from −0.02270 to −0.00299, and the one-plus-two-hop
   differences from −0.04317 to −0.00525, consistent with the mean differences
   of −0.0085 and −0.0156.
2. *No false replication.* The table states explicitly that the eight tasks are
   not independent replicates and that the decomposition offers only
   task-level summaries, so no per-isolate paired intervals are constructed.
3. *Fixed-filter wording corrected.* The fixed graph filter changes both the
   feature columns and the number of coefficients the downstream probe fits;
   the Supplementary Methods now state that the comparison does not isolate
   adjacency topology from the resulting change in the feature space.
4. *Main-text conclusion narrowed.* The main text reports that appending fixed
   neighbourhood features shows no mean improvement on the eight-task subset,
   and that this does not rule out learnable propagation-graph methods.

Location: Results subsection on the fixed neighbourhood filter; Supplementary
Table S21b; Supplementary Methods "Fixed graph filter".

---

## Point 3 — The third priority: add a credible same-task baseline

**Reviewer point.** Add a same-task baseline evaluated against the same test
objects, labels, folds and information-visible scope, with reported paired
values. The existing heterogeneous citation in Table S24 can only establish
research background.

**Response.** A full reproduction of PanKA is not feasible under the frozen
data: the published method depends on an independent PanTA + Prokka toolchain
and three heterogeneous feature classes, and re-annotating all 9,412 isolates
with Prokka is not tractable. We therefore implemented an honest
same-protocol comparator rather than overstating a full PanKA reproduction.

1. *PanKA-style gradient-boosting comparator.* On the identical 22,319-family
   presence matrices, reusing the frozen folds and the same labels, we replaced
   the logistic-regression learner with PanKA's LightGBM learner, using
   in-fold SelectKBest (chi-square, k = 2,000), class-weight balancing, 300
   trees, learning rate 0.05 and 31 leaves.
2. *Macro values.* Mean average precision moves from 0.79055 to 0.85716 for the
   expanded workflow and from 0.57495 to 0.61779 for the single-reference
   workflow under the boosted learner. The macro gap is 0.2394 under LightGBM
   versus 0.2156 under logistic regression.
3. *Ordering is learner-independent.* The expanded workflow exceeds the
   single-reference workflow on all 33 tasks under both learners (33 of 33, no
   reversals), showing that the workflow ordering does not depend on the
   logistic-regression choice.
4. *New Supplementary Table S27.* The full per-task values for both learners
   are reported, and the main text adds a dedicated quantitative subsection.
   The method is named a "PanKA-style gradient-boosting comparator under an
   identical protocol" and is not presented as a complete PanKA run.

Location: Results subsection "PanKA-style gradient-boosting comparator";
Supplementary Table S27.

---

## Point 4 — Internal validation: the two supplementary recomputations

**Reviewer point.** Recompute the main comparison and the auditable-record and
known-sequence-type strata; retain direction while noting the smaller gain on
the subset.

**Response.** We independently recomputed both from the frozen out-of-fold
predictions, using 2,000 ST-grouped resamples (seed 20261222), with unknown
STs treated as single-isolate groups.

1. *Main comparison confirmed.* The full 33-task point difference is +0.2156
   over 1,010 groups, with a 95% interval of [+0.1963, +0.2388].
2. *Common-task row.* Excluding cephalothin, the 32-task difference is +0.2201,
   interval [+0.1998, +0.2425].
3. *Auditable BioSample subset.* On the 4,261 isolates with a resolvable
   BioSample, and excluding cephalothin (which retains only 101 resistant
   labels there), the 32-task difference is +0.1731 over 631 groups, interval
   [+0.1531, +0.1950], covering 45,753 pairs. The smaller gain reflects subset
   composition, label balance and task makeup; it does not establish leakage
   or an independent workflow.
4. *Known-ST row.* Excluding the 95 unknown-ST isolates leaves 9,317 isolates;
   the 33-task point difference is +0.2166 (point estimate only).
5. *New main-text Table 3.* All four rows are reported, and Supplementary
   Table S25b documents the accession matching status.

Location: main-text Table 3; Supplementary Table S25b.

---

## Point 5 — External validation: the paired evidence added

**Reviewer point.** On the 735-isolate, 5,611-record disk-diffusion set, add
the eight paired differences and intervals, state the three results directly,
and avoid presenting the point estimates as eight proven significant
improvements.

**Response.** We independently recomputed the external comparison using 5,000
ST-grouped and 5,000 isolate resamples (seed 20261222), with 170 groups
(147 known STs and 23 untyped single-isolate groups).

1. *Macro result.* The expanded macro AP is 0.7721 against 0.5259, a difference
   of +0.2461. The ST-grouped interval is [+0.1945, +0.2690] and the
   isolate-level interval is [+0.2193, +0.2680].
2. *Per-task paired table.* Supplementary Table S18 now reports n, the paired
   AP difference and the ST-grouped 95% interval for all eight tasks. Seven of
   the eight intervals exclude zero; the ciprofloxacin interval crosses zero
   ([−0.030, +0.070]). We state that all eight point estimates are positive,
   not that all eight are proven improvements, and note that these are
   uncorrected correlated comparisons rather than a multiplicity-adjusted
   family.
3. *Composition of the mean.* Ertapenem, gentamicin and piperacillin/
   tazobactam account for about 77% of the sum of the eight differences; the
   mean difference over the other five tasks is +0.091. This post hoc
   decomposition describes heterogeneity and is not used to re-select
   endpoints.
4. *Meropenem operating point.* At the 0.5 threshold, only 10 of 120
   disk-labelled resistant isolates are detected (110 missed), a sensitivity
   of 8.3%, alongside a specificity of 98.35%. The two are reported together
   so that the curve value cannot be read as clinical applicability.

Location: External validation subsection; Supplementary Table S18.

---

## Point 6 — The nine item-by-item checks

We address each of the nine R2 follow-up items and the residual edits listed.

**Item 1 — Gain attribution.** S587 no longer claims only topology changes;
the fixed-filter wording now states that feature columns and coefficient count
change together. M71 no longer describes the absence of improvement as "no
discriminative information," and M117 no longer compares cross-species gain
magnitude against M103.

**Item 2 — Denominators and versions.** The cleaning funnel is reported in two
stages: 9,413 isolates after cleaning (from 266,659 raw records, dropping
154,075 missing, 4,069 intermediate/non-binary and 155 hard R/S conflicts)
and 9,412 after endpoint selection. M155 no longer writes "merged," and
Supplementary Table S1 is rebuilt row by row from the frozen predictions so
all 33 rows match.

**Item 3 — External cohort.** The 735-isolate record counts and the new-ST
39-isolate judgment are in S18. The 696 + 40 + 26 = 762 typed/untyped
accounting is reconciled (736 typed, 26 untyped), and the per-task intervals
now appear in S18.

**Item 4 — Reference labels.** The chloramphenicol row is removed; the two
exclusion categories (intermediate band and ATU) are listed separately, and
the four same-isolate label disagreements are reported. The eight MIC-only
endpoints and the 0.760 mean are withdrawn; 0.8265 is kept only as a
row-deletion check on the seven remaining tasks, and the four overlapping
MIC/disk tasks are not reported as a separate macro mean.

**Item 5 — Statistics and Figure 4.** S478–S516 no longer claim significance
or retain Wilcoxon/BH columns. The resampling convention is stated with both
raw counts (0/800 and 61/800) and add-one counts (1/801 and 62/801).

**Item 6 — Mixed samples.** S23 no longer assigns high recall to DLE alone;
S29 uses the other comparator. The two conditions that exceed the feasible
bound are described as feasible after truncation, with residuals reported,
avoiding any claim of full satisfaction.

**Item 7 — Independence.** S557 and S569 no longer assert full-sample overlap;
the seven-genome Figure 2 holdout claim is corrected (see Point 7).

**Item 8 — Figures and citations.** The first author of reference [2] is
corrected to Gautreau; S184 and reference 398 now point to references 6–8;
Figure 4's legend drug names are corrected, and the Figure 2 partition result
is cross-referred to Supplementary Figure S5.

**Item 9 — Release package.** The module and manifest inconsistencies are
corrected and the archive links remain clearly marked as placeholders; the
static checks are detailed in Point 9.

Location: throughout the main text and supplement; reference list.

---

## Point 7 — Figure 2: the holdout design requires source records

**Reviewer point.** The seven entries in batch_compare.csv all appear in the
construction matrix, and a sample having separately named leave and full files
does not establish that a full-library intersection leaked. Without the
per-evaluation reference version, exclusion records and the truth-value
denominator, the holdout wording should be removed.

**Response.** We removed the independent-holdout claim.

1. *Comparison, not holdout.* Figure 2 is now described as a coverage
   comparison across seven comparison genomes; the caption and main text no
   longer call it a holdout.
2. *Coverage descriptors retained.* The 99.48% and 84.37% values are presented
   as coverage descriptions from the existing summary files, not as evidence
   of a frozen independent holdout.
3. *Partition result cross-referred.* The partition analysis is reported in
   Supplementary Figure S5 rather than as an independent Figure 2 claim.

Location: Figure 2 subsection and caption; Supplementary Figure S5.

---

## Point 8 — Data and manuscript must use the same version

**Reviewer point.** The meropenem expanded AP should be 0.231 against the
frozen result, not 0.236; the interpolation maximum difference of 0.0047
applies only to the expanded library while the control reaches 0.0059; the 33
complete confusion counts were missing; and the Figure S4 annotation and
S23/S29 values were inconsistent.

**Response.** All version mismatches are reconciled.

1. *Meropenem.* The main text and supplement report 0.231, and the figure
   plotting script now reads the frozen values.
2. *PR-curve convention.* We independently recomputed the stepwise and
   trapezoidal areas. The maximum difference between the two conventions is
   0.004693 for the expanded view and 0.005914 for the control view, reported
   separately.
3. *Complete confusion counts.* New Supplementary Table S26 reports the full
   fixed-threshold confusion counts for all 33 tasks, ordered by balanced
   accuracy.
4. *Figure S4 annotation.* The mock figure shows the unjudged entries as 0 and
   0.001, with the single error at 0.01; the caption now matches.
5. *Reference spelling.* Reference [2] is corrected to Gautreau, and the main
   text reports the actual same-protocol measurements against the cited
   literature values.

Location: Methods; Supplementary Tables S18, S26; Figure S4; reference list.

---

## Point 9 — Static checks on the released package

**Reviewer point.** The README and build_pyg_data_308.py reference
panpath.data, which the 173 files appeared not to contain; pyproject is 0.2.0
while the package __init__ still reported 0.1.0; the README retained the old
210,066,428-element claim; and the manifest listed directories that do not
exist.

**Response.** We verified the current package and corrected every item.

1. *panpath.data confirmed present.* The module `panpath/data/` exists and
   `from panpath.data import build_pangenome_data` succeeds; the reviewer's
   static observation appears to reflect an older unpacked copy.
2. *Version aligned.* `src/panpath/__init__.py` now reports 0.2.0, matching
   pyproject, and the pyproject description uses the workflow-comparison
   framing.
3. *README rewritten.* The old 210,066,428-element promotion is removed; the
   subtitle, opening and Highlights describe the joint workflow effect and the
   PanKA-style learner. A separate working-directory test no longer replaces
   the package test.
4. *Manifest corrected.* The regeneration map now matches the actual workflow
   directory names (03_feature_engineering, 04_gene_annotation,
   05_clinical_inference, and so on), and the graph-gain decomposition is
   described as a fixed-filter diagnostic.
5. *Imports and resampling scripts.* A root conftest.py places src first on
   sys.path so the site-packages 0.1.0 copy cannot shadow the release; the
   grouped internal and external bootstrap scripts are added under
   workflows/10_reviewer_experiments and resolve the data root through the
   PANPATH_ROOT environment variable rather than hard-coded paths.
6. *Verification.* With no PYTHONPATH set, pytest passes all 11 tests and
   compileall succeeds on the full source. The optional torch/esm dependencies
   are declared as optional, so their modules not importing in the base
   environment is expected.
7. *Placeholders.* The data DOI and repository address remain explicit
   placeholders to be replaced under the journal's availability policy before
   submission; they are not presented as live links.

Location: PanPath-release repository; README; pyproject; conftest;
data_artifacts_manifest; workflows/10_reviewer_experiments.

---

## Replacement English summary

The report offered a replacement English summary. Our revised abstract is
consistent with it and retains the full quantitative content. The relevant
sentences now read, in substance:

> Across 33 recorded phenotype tasks representing 32 drugs, the expanded
> reference workflow yielded higher mean out-of-fold average precision than
> the MG1655 workflow (0.791 versus 0.575). The classifier used family
> presence without graph edges. Appending fixed neighbourhood features showed
> no mean improvement in an eight-task subset, and a LightGBM sensitivity
> analysis preserved the workflow ordering on all 33 tasks. The comparison does
> not isolate reference breadth from other differences between the workflows.

The verified scope is specific. The paired workflow comparison and its 90,185
records reproduce from the frozen matrices; the internal and external
cluster-bootstrap intervals regenerate deterministically, with the external
group order fixed across processes; the figure scripts read the frozen
out-of-fold artifacts; and 12 package tests, including the data-module import,
pass under pytest. Two items remain outside this verification: the complete
PanKA pipeline was not re-run because it requires an independent PanTA/Prokka
toolchain and re-annotation of all 9,412 genomes, and no wet-laboratory
experiment, new cohort or clinical deployment was undertaken, consistent with
the retrospective design.
