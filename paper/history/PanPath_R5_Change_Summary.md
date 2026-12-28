# PanPath R5 Change Summary: the Reference-Coordinate Framework and Seven Upgrades

This revision reframes the work from a harmonised comparison of two reference
workflows into a **science of reference coordinate systems**, and implements
seven priority upgrades (S1–S7). Reference construction is now a measurable
problem with a saturation law, a principled optimisation algorithm and
cross-species generality. Each item below states the change, its quantitative
result and its location in the main text and Supplementary Information.

## S1 Completeness metrics and scaling learning curves

- Added 25 frozen configurations: three discrete partitions, ten prevalence
  thresholds and twelve random node subsets, all evaluated on identical
  grouped folds with balanced logistic regression.
- Discrete partitions: persistent macro AP 0.506, persistent-plus-shell 0.775,
  full 0.791; the persistent-to-shell increment (+0.269) accounts for 94.7% of
  the total gain, while shell-to-cloud adds only +0.015.
- The prevalence curve turns over between 30% and 40% of nodes (0.773 at 30%,
  0.788 at 90%); at a 10% node budget random subsets average 0.746, far above
  0.495 for prevalence selection.
- Location: Fig. 3, Table 2; Fig. S9, Table S28.

## S2 Mechanism decomposition of the gain

- Baseline-compensation regression: slope −0.353, intercept 0.419
  (\(R^2=0.428\)); weaker baselines gain more.
- Mechanism contrast: acquired mobile-element tasks average a 0.226 gain
  versus 0.117 for chromosomal point-mutation tasks, a 0.109 difference; the
  label-permutation test gives \(p=0.133\), so the direction matches the
  hypothesis but the contrast is not statistically significant, reported as
  such.
- Partition signal share: persistent 4.2%, shell 63.0%, cloud 32.7%,
  reproducing shell dominance from the model side.
- Location: Results; Table S29.

## S3 De-transduction and independent replication in K. pneumoniae

- Rebuilt the reference without evaluated genomes and reran ten drugs fully
  inductively; the independent set reaches macro AP 0.851 for the full library
  versus 0.638 for persistent (+0.213).
- Inductive and transductive results are highly consistent, with differences
  on the order of \(10^{-3}\) (at most 2.87×10⁻⁴ for the full library and
  1.30×10⁻³ for persistent); bitwise identity is not claimed.
- Location: Fig. 5, Results; Table S30.

## S4 Applicability domain and gain predictor

- Domain labels: seven robust, 25 moderate and one boundary task (the
  ciprofloxacin external confidence interval crosses zero).
- The leave-one-out gain predictor reaches \(R^2=0.376\), correlation 0.625;
  standardised coefficients are −0.081 for baseline AP, +0.041 for shell
  signal, −0.004 for cloud signal and −0.024 for the quinolone indicator.
- Location: Results; Table S31.

## S5 Principled reference selection

- A submodular facility-location greedy with the \(1-1/e\) guarantee; five
  greedy genomes retain 93.6% of full performance, ten retain 98.1% and forty
  retain 99.8%.
- The smallest budget reaching 95% of full performance is ten genomes, and the
  smallest reaching 99% is forty.
- The greedy advantage is reported honestly: effectively tied with random at
  \(k=10\), ahead by about 0.008 at \(k=40\) and about 0.003 at \(k=150\).
- Performance saturates far earlier than node coverage: forty genomes cover
  only 73.0% of nodes yet deliver 99.8% of performance, while 191 genomes are
  needed to cover 99% of nodes.
- Location: Fig. 4, Table 3; Fig. S10, Table S32.

## S6 Cross-species test (Staphylococcus aureus)

- 400 isolates, eight drugs, 7,933 nodes, 111 lineage groups, five folds of 80
  isolates, fully inductive.
- Macro AP: persistent-plus-shell 0.783 (best), full 0.764, persistent-only
  0.404; increments over the persistent baseline are +0.379 and +0.360.
- The cloud partition is mildly harmful at this small sample size; the eight
  drugs are the principal, well-sampled phenotypes and are distinguished from
  the other drugs.
- Location: Fig. 5, Table 4; Fig. S11, Table S33.

## S7 Narrative and conceptual upgrade, full-text integration

- The new title centres on reference coordinates; the absence of a topology
  gain is converted from an isolated negative into positive evidence that
  reference value lies in coordinate completeness and traceable organisation,
  not adjacency.
- The English main text is fully rewritten with ten conceptually ordered
  Results sections, and the Chinese main text is composed anew rather than
  translated.
- Both Supplementary Information files are updated to Figures S1–S11 and
  Tables S1–S33, with the S1–S6 methods added; references [45]–[47] are new.
- Defensive phrasing and boilerplate disclaimers are removed. Main conclusions
  and figures stay in the main text; supporting and additional work goes to
  the Supplementary Information, with numbering and cross-references checked
  item by item.

## Code package

- New workflow 13 (reference-coordinate analysis) carries the S1–S6 scripts and
  the end-to-end *S. aureus* build; workflow 12 gains the reference-coordinate
  plotting script.
- Debug and one-off scripts are removed; the version is raised to 0.3.0, with
  the README, data manifest and figure map updated, committed and repackaged.
