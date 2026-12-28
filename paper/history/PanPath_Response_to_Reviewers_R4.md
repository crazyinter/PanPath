# PanPath — Response to Reviewers, Round 4

We thank the reviewer for the focused pre-submission check. The central
retrospective comparison is retained: under sequence-type-grouped
cross-validation, the expanded species-wide workflow reaches a mean
out-of-fold average precision of 0.791 versus 0.575 for the MG1655 workflow,
a paired difference of +0.216. We have corrected the three substantive issues
and the editorial checklist below. Every change is reported with its location
and the supporting number.

---

## 1. The LightGBM comparison is now framed as a sensitivity analysis

The reviewer noted that "isolates the estimator choice" overstated the
comparison and that "learner-independent" could be read as a claim for all
learners. We have removed both phrases and reframed the work throughout.

- **Abstract and main-text heading.** The section is now titled "LightGBM
  sensitivity analysis preserves the workflow ordering," and the abstract
  describes "a LightGBM sensitivity analysis—within-fold feature selection
  followed by gradient boosting under the same presence matrices, folds and
  labels."
- **Scope is stated directly.** The analysis holds the 22,319-family presence
  matrices, labels and fold assignment fixed; within each fold it selects the
  2,000 strongest chi-square features and then fits LightGBM (300 trees,
  learning rate 0.05, 31 leaves, class-imbalance weighting). It is not a
  reproduction of the complete PanKA pipeline, which uses an independent PanTA
  and Prokka toolchain and three heterogeneous feature types.
- **Quantitative results.** The expanded workflow moves from 0.791 under
  logistic regression to 0.857 under LightGBM, and the single-reference
  workflow from 0.575 to 0.618; the macro gap is 0.239 under LightGBM versus
  0.216 under logistic regression. The expanded workflow is higher on all 33
  tasks under both specifications. LightGBM exceeds logistic regression on
  31 of the 33 expanded-library tasks and on 28 of the 33 single-reference
  tasks, and the between-workflow gap widens on 21 tasks and narrows on 12.
- **Table S27** carries the same title and the per-task values. The historical
  comparator file is retained for provenance only and is no longer used for
  reporting.

---

## 2. Statistical intervals, sample independence and external evidence

### 2.1 Intervals are unified to the frozen, deterministic values

- **Internal cohort (Table 3 and main text).** The full-cohort 33-task interval
  is [+0.1963, +0.2388] over 1,010 ST groups (point estimate +0.2156); the
  common 32-task interval is [+0.1998, +0.2425] and the BioSample-auditable
  interval is [+0.1531, +0.1950] over 631 groups. The previous main-text value
  [+0.1970, +0.2380] has been corrected.
- **External cohort (Fig. 6 and Table S18).** The macro difference is +0.2461,
  with an ST-group interval of [+0.1945, +0.2692] and an isolate interval of
  [+0.2193, +0.2680]. The per-task intervals are regenerated; seven of eight
  exclude zero and the ciprofloxacin interval [−0.031, +0.071] spans zero.

### 2.2 The external bootstrap is deterministic

The reviewer identified that `group_bootstrap_external.py` enumerated groups
from an unordered set, so a fixed seed still drew different groups across
processes. We now enumerate a deterministically sorted group list in both the
internal and external scripts. Re-running the 5,000-draw external bootstrap
under `PYTHONHASHSEED` 0 and 12345 returns the identical macro and per-task
intervals. The regenerated artifact is the single authoritative version used
by the manuscript, Table S18 and Fig. 6.

### 2.3 Sample independence reports a verified count and an undetermined count

- The unconditional statement that zero overlap held across all 9,412 isolates
  has been removed. The reference–cohort audit now distinguishes two routes.
- **Genome-accession route.** The 308 construction genomes are compared
  directly against the 9,412 CV-cohort accessions; 133 are retrievable
  elsewhere in BV-BRC but none matches a CV-cohort genome, so the reference is
  a frozen independent one.
- **Reverse BioSample route.** No shared BioSample accession is detected among
  the 4,261 isolates with a non-empty accession; overlap cannot be assessed
  through this identifier for the remaining 5,151 isolates. Table S25 and the
  main text state both counts.

### 2.4 External denominators and the meropenem operating point

- The 736 isolates with disk records and the 736 isolates carrying an assigned
  sequence type are now stated to be different sets; the disk set yields 735
  evaluable isolates after one exclusion.
- Meropenem reports sensitivity 8.3% (10 of 120 resistant isolates detected)
  alongside specificity 98.35%, balanced accuracy 0.533. The unsupported
  "roughly 3–15%" interval has been deleted from the prior response and no
  such interval appears in the manuscript.

---

## 3. Release package reproducibility, including the packaging defect

### 3.1 Root cause of the missing modules

The reviewer is correct that the formal ZIP omitted
`src/panpath/data/__init__.py` and `pangenome_loader.py`. The root `.gitignore`
contained an unanchored `data/` rule, which Git applies to any directory of
that name at any depth. `git check-ignore -v` confirmed both source files were
ignored, and `git ls-files src/panpath/data/` was empty, so `git archive`
excluded them.

### 3.2 Fix and verification

- The `data/`, `results/` and `graphs/` rules are now anchored to the repository
  root (`/data/`, `/results/`, `/graphs/`) with an explanatory comment.
- `git check-ignore` now returns no match for the `src/panpath/data` files while
  the root data directory remains correctly ignored; all 30 files under `src/`
  are tracked, including the two previously omitted modules.
- A new test, `test_data_module_imports`, imports the `panpath.data` module
  directly. The full suite of 12 tests passes under pytest and `compileall`
  succeeds on the source tree.

### 3.3 Figure scripts read the frozen artifacts

- Figures 3 and 6 scripts now read the frozen out-of-fold arrays and the
  deterministic bootstrap artifact rather than legacy CSV files; the Figure 4
  fixed-threshold script is included and the figure-script README maps all six
  figures to their upstream data sources.
- The LightGBM script runs end to end and writes `lightgbm_sensitivity.json`,
  reproducing the macro values in Section 1 (0.791/0.575 and 0.857/0.618).
- The data artifacts manifest now lists the LightGBM and bootstrap artifacts,
  connects each result to its archived file, and states that the repository and
  DOI identifiers are placeholders replaced under the journal availability
  policy before submission.

---

## 4. Editorial checklist

- **Terminology and denominators.** The panel is described as 32 distinct drugs
  across 33 label tasks. The two recorded amoxicillin/clavulanic acid names
  refer to one drug but are retained as separate prediction tasks (n = 4,406 and
  n = 345, no isolate overlap), and all 33 tasks are weighted equally in the
  macro average. The cleaning funnel now states that repeated measurements were
  consolidated into 103,249 groups before 155 conflict groups were removed,
  leaving 103,094 groups over 9,413 isolates.
- **Figures 2 and 6.** The Figure 2 title reads "seven comparison genomes"; the
  Figure 6 internal values match the frozen data (AMC 0.671, FOX 0.786,
  ETP 0.724, MEM 0.231).
- **Wording.** The three largest absolute gains are gentamicin, imipenem and
  ceftazidime; trimethoprim/sulfamethoxazole ranks eleventh by absolute
  difference. The discussion no longer draws a general boundary around graph
  neural networks or states that nodes are already sufficient, and the mutation
  result is described as a within-cohort association rather than transferable
  evidence.
- **Cross-references and software.** The main-text supplement range now runs to
  S27 and lists S6b, S21b and S25b; Table S24 is described as cross-cohort
  literature values rather than a harmonised comparison; the statistical methods
  state the five-fold grouped design, the isolate and ST-group sampling units,
  the 5,000-draw external resampling and the Python/NumPy/scikit-learn
  implementation. The unused R citation has been removed and references
  renumbered to [1]–[44].

The manuscript, supplement and release package are now aligned on the same
frozen numbers, with the verified scope and the remaining boundary—no complete
PanKA re-run and no wet-laboratory or clinical validation—stated explicitly.
