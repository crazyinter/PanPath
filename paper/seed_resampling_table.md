# Seed and resampling reference table

All stochastic steps use fixed seeds so the reported numbers are reproducible. This table collects every
randomisation, its size and its seed; the corresponding code is in the workflow scripts referenced by the
repository README.

| Step | Randomisation | Size | Seed / stream | Reported in |
|---|---|---|---|---|
| S1 random node subsets | Uniform node masking | 3 seeds × 4 fractions | Fixed seeds set in the scaling script | Fig. 3, Table S34 |
| S1 interval bootstrap | Paired isolate-level bootstrap | 1,000 aligned draws | Fixed bootstrap seed | Fig. 3, Table S34 |
| S2 mechanism contrast | Label permutation | 1,000 permutations | Fixed permutation seed | Results, Tables S28–S29 |
| S5 random genome controls | Random genome subsets | 20 per budget | RNG stream seeded \(1000+k\) | Table 3, Fig. 4, Table S35 |
| Internal paired intervals | Paired isolate bootstrap | 800 resamples | 20261220 | Fig. 6, Table S26 |
| Internal cohort interval | Whole ST-group resampling | 2,000 draws | 20261222 | Results, Table S25c |
| External cohort interval | Whole ST-group resampling | 5,000 draws | 20261222 | Fig. 7, Table S18 |
| M11 split-seed uncertainty | Independent grouped re-splits | 7 seeds | 20261218, 7, 77, 101, 202, 303, 404 | Results, Table S41 |
| M12 rank test and power analysis | Per-repeat genome permutation | 20 repeats | RNG stream \(1000+k\) | Table S35, m12_rank_power.json |
| M16 harmonised benchmark | Down-sampling then grouped split | 2,000 isolates | Down-sample 20261219; split 20261218 | Table 6 |
| M8 KP mask audit | Fold assignment | 5 folds | 20261218 | Table S40 |
| M7 lineage-leakage audit | PCA on core coordinates | 30 components | random_state 0 | Table S41 |
| M14 threshold calibration | Deterministic fixed thresholds | — | No random step | Table S39 |

**Notes.**
- Bootstrap intervals are percentile intervals on paired differences; the one-sided resampling proportion
  \((1+\#\{d^{(b)}\le0\})/(1+B)\) is reported alongside but is not interpreted as a two-sided test.
- The intervals quantify sampling under fixed predictions and fixed folds. They do not include the extra
  uncertainty that would result from resplitting or rebuilding the reference; this scope limit is stated in
  the Discussion and the Reporting Summary.
- Random node and genome subsets are the only sampling-based controls and are kept separate from the
  deterministic prevalence-ranked and greedy orderings.
