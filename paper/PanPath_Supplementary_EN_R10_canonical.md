# PanPath — Supplementary Information

> This supplement contains the supplementary figures, supplementary tables and additional method details beyond the main text. Supplementary Figures are numbered S1–S12. Supplementary Tables comprise 56 numbered tables (S1–S56) plus four inserted tables (S6b, S21b, S25b and S25c); S6b follows S6, S21b precedes S21, and S25b/S25c follow S25. Tables S28–S41 and Figures S9–S12 hold the pre-P0 coordinate-scaling, mechanism, gain-heterogeneity, coverage-mask selection, resampling, threshold and secondary-species analyses. Tables S42–S56 report the P0 endpoint audit, matched-dimensional controls, exact-depth real-read validation, depth/background perturbations, rebuilt-reference budgets, reference-construction resampling, canonical retraining, fold-local selection, metadata audit, conditional gains, propagation control, MEM667 increment, strict fold-specific *K. pneumoniae* rebuild, same-protocol tree baseline and output manifest. "Display file" paths are relative to the repository root; embedded figure paths in the main manuscript are relative to its `paper/` directory. Detailed neutral, negative and scope-limiting interpretations are organized by topic in the companion document `PanPath_Supplementary_Notes_R10.md` (Notes N1–N11), with pointers back to the tables and machine-readable outputs below. In R10, Table S48 and its regenerated canonical folds define the primary performance benchmark; the original spelling-preserving 90,185-pair matrix remains the frozen legacy protocol for Tables S1–S47 and the associated partition, scaling, budget, propagation and dimension controls unless a table explicitly states otherwise.

---

## Supplementary Figures

### Figure S1 Structural partition of nodes by background interpretability

Of the 22,319 nodes in the full graph, 19,040 are *E. coli*-specific nodes (unexplainable by the genomes of nine background species) and 3,279 are taxonomically ambiguous nodes (explainable by closely related Enterobacteriaceae). Specific nodes provide the reliable basis for species detection and abundance estimation, whereas ambiguous nodes are handled by soft attribution.

> Display file: data/05_results/figures/wp6_structure.png

### Figure S2 Linear relationship between the specific-node read fraction and true abundance

Across seven mock abundance gradients, the read fraction on specific nodes and the true *E. coli* abundance lie almost exactly on y = x in log coordinates. After calibration, the abundance error at every gradient is no more than 0.0007, with negative background noise of about 0.05%.

> Display file: data/05_results/figures/wp6_abundance.png

### Figure S3 False-positive nodes: unfiltered baseline versus DLE attribution

The unfiltered baseline yields about 590 false-positive nodes per sample, and DLE attribution reduces this to 30–63, a drop of roughly 90%. This precision comes with conservative node recall of 0.52–0.75 at intermediate and high abundance; the high-recall counterpart (COA) is compared in Table S6.

> Display file: data/05_results/figures/wp6_fp.png

### Figure S4 Heat map of phenotype inference on mock communities

These wgsim mock-community measurements are distinct from the real-read spike-in results in Table S5. After depth normalisation, phenotype accuracy across attributable wgsim samples is 29/30. The single error is gentamicin at the 0.01 fraction (insufficient target coverage); the 0 and 0.001 fractions are below detection and marked n/a, receiving no erroneous attribution. The five fractions from 0.01 to 1 give 30 drug-level judgements, of which 29 are correct.

> Display file: data/05_results/figures/wp6_phenotype.png

### Figure S5 Three-partition coverage and node coverage of the graph versus linear reference

Across seven comparison genomes, the graph and linear reference are nearly tied in the persistent partition, while the graph leads by a wide margin in the shell and cloud partitions. The static node space visible to the graph occupies 82.6% of the full graph, against only 18.4% for the linear reference. These static visible-node fractions differ from the simulated-read overall node coverage reported in the main text (99.48% versus 84.37%) and from the partition-specific read-derived cloud coverage (74.08% versus 0.12%); isolate-level mean genome coverage under a mask is another quantity reported in Table 2. All are reference-coverage statistics under simulated reads, not clinical mapping yields.

> Display files: data/05_results/figures/wp3_partition.png and wp35_coverage.png

### Figure S6 Enrichment of known resistance nodes and functional retrieval

For six representative antibiotics (ciprofloxacin, ceftazidime, gentamicin, ampicillin, trimethoprim/sulfamethoxazole and meropenem), the top-50 coefficient nodes are enriched 30–68-fold for CARD known resistance nodes relative to random expectation; enrichment values for the remaining endpoints are provided in the source data. Functional nearest-neighbour retrieval on the graph representation reaches R@1 of 0.642 and R@5 of 0.766, above ESM-only, supporting neighbour-based completion of unannotated nodes.

> Display file: data/05_results/figures/wp35_interpretation.png

### Figure S7 Agreement of community abundance estimates with true values

With a real premature-infant faecal community as background and real sequencing reads from the target strain spiked in, estimated and true abundance lie on y = x across six gradients with no systematic bias, showing that specific-read calibration holds under real sequencing error and GC bias.

> Display file: data/05_results/figures/wp6_real_abundance.png

### Figure S8 Node convergence and resistance probabilities for real nanopore long reads

Across four real ONT replicate runs of the same *E. coli* sample at different depths, the number of graph-anchored nodes rises from 589 to 4,982 and stays above the linear reference throughout. Resistance probabilities converge with depth. Strong signals (AMP R; MEM/FOX/ETP S) are consistent at all depths. The weak signals are unstable at low depth: AMC crosses the 0.5 line twice, at 3,194 reads (0.74) and at the deepest run (1.00), but falls back to 0.09 at 4,920 reads, whereas CIP crosses 0.5 only in the deepest run (1.00). The non-monotonic AMC trajectory at shallow depth shows that a single sub-threshold crossing is not a stable call before the probability settles at full depth.

> Display file: data/05_results/figures/wp10_nanopore_convergence.png

### Figure S9 Reference-coordinate scaling and learning curves (S1)

The three panels reproduce the main-text scaling relationship from the 25 frozen configurations: the discrete persistent, persistent-plus-shell and all partitions with their increments; the prevalence-ranked learning curve with its 30–40% saturation region; and random node subsets against prevalence-ranked selection, showing that at low node fractions random selection reaches the discriminative shell coordinates that prevalence ranking misses.

> Display file: data/05_results/figures/fig_s1_scaling.png

### Figure S10 Coverage-mask selection versus genome budget

Reproduced from main-text Fig. 4 for reader reference; identical artwork.

The left panel plots masked-matrix macro AP and node coverage against the number of selected genomes, with nominal 95% and 99% performance lines; the right panel compares greedy selection with random coordinate masks at matched budgets. These are masks of the fixed family matrix, not rebuilt reference indexes.

> Display file: data/05_results/figures/fig_s5_selection.png

### Figure S11 Secondary-species analyses

Reproduced from main-text Fig. 5 for reader reference; identical artwork.

Panels a and b show the strict per-fold *S. aureus* coordinate rebuild and per-drug results. Panel c compares matched persistent-plus-shell minus persistent gains for *E. coli* (frozen-label P0-10), *S. aureus* (strict per-fold rebuild) and *K. pneumoniae* (P0-12, in which every fold rebuilds the family database from its 284 training genomes). The earlier cohort-wide *K. pneumoniae* mask analysis is retained only as a leakage/masking audit in Tables S30 and S40. The three species panels differ in endpoint count, input encoding and interval construction and support a common direction rather than a ranked effect-size comparison.

> Display file: data/05_results/figures/fig_s6_species.png

### Figure S12 Fixed-threshold operating characteristics

Out-of-fold probabilities were thresholded at 0.5 for the descriptive threshold audit. Boxes summarise balanced accuracy, sensitivity and specificity across endpoint columns; full confusion counts are in Table S26. The balanced-training class weights make this a non-calibrated default threshold rather than a clinical cutoff.

> Display file: data/05_results/figures/fig4_fixed_threshold.png

---

## Supplementary Tables

### Table S1 Complete grouped-CV AUPRC data for all 33 antibiotics

Under ST grouping, the pangenome-graph AUPRC exceeds the linear reference for every one of the 33 antibiotics.

| Antibiotic | n | Resistant | Species-wide family-library AUPRC | MG1655 single-reference AUPRC |
|---|---|---|---|---|
| ciprofloxacin | 7966 | 2410 | 0.863 | 0.727 |
| gentamicin | 7934 | 1219 | 0.840 | 0.330 |
| ceftazidime | 7633 | 1205 | 0.769 | 0.386 |
| cefotaxime | 7269 | 1751 | 0.878 | 0.497 |
| ampicillin | 7177 | 4270 | 0.957 | 0.780 |
| piperacillin/tazobactam | 6406 | 504 | 0.484 | 0.163 |
| meropenem | 6471 | 100 | 0.231 | 0.058 |
| trimethoprim/sulfamethoxazole | 4741 | 1900 | 0.889 | 0.618 |
| cefuroxime | 4678 | 712 | 0.632 | 0.320 |
| amoxicillin/clavulanic acid | 4406 | 1481 | 0.671 | 0.435 |
| imipenem | 2307 | 138 | 0.710 | 0.282 |
| nalidixic acid | 1769 | 734 | 0.896 | 0.726 |
| aztreonam | 1756 | 618 | 0.777 | 0.600 |
| cefepime | 1742 | 491 | 0.670 | 0.464 |
| cefoxitin | 1720 | 486 | 0.786 | 0.472 |
| tobramycin | 1666 | 383 | 0.760 | 0.393 |
| tetracycline | 1550 | 1105 | 0.952 | 0.812 |
| chloramphenicol | 1326 | 752 | 0.920 | 0.694 |
| amoxicillin | 1241 | 767 | 0.928 | 0.717 |
| trimethoprim | 1225 | 540 | 0.856 | 0.538 |
| ertapenem | 1098 | 234 | 0.724 | 0.378 |
| ceftriaxone | 1051 | 499 | 0.918 | 0.744 |
| cefazolin | 987 | 827 | 0.951 | 0.867 |
| streptomycin | 973 | 736 | 0.919 | 0.796 |
| levofloxacin | 959 | 768 | 0.910 | 0.867 |
| ampicillin/sulbactam | 725 | 507 | 0.874 | 0.777 |
| kanamycin | 600 | 477 | 0.913 | 0.846 |
| doxycycline | 556 | 440 | 0.935 | 0.815 |
| cefotaxime/clavulanic acid | 540 | 295 | 0.614 | 0.511 |
| ceftazidime/clavulanic acid | 539 | 136 | 0.466 | 0.319 |
| cephalothin | 441 | 302 | 0.964 | 0.893 |
| sulfamethoxazole | 388 | 199 | 0.828 | 0.595 |
| amoxycillin/clavulanic acid | 345 | 185 | 0.600 | 0.554 |

### Table S2 Distribution of base-level mutation sites (full 9,412 isolates)

| Site | Wild type | Wild-type isolates | Main mutations (isolates) | Unreadable |
|---|---|---|---|---|
| gyrA 83 | S | 6198 | L 3122, A 66, V 8 | 16 |
| gyrA 87 | D | 6919 | N 2303, Y 111, G 36, H 14 | 16 |
| parC 80 | S | 6917 | I 2422, R 44 | 27 |
| parC 84 | E | 8486 | V 791, G 90, K 11 | 27 |
| parE 476 | D | 9382 | I 1, N 1 | 28 |

### Table S3 The nine background species in complex communities

| Key | Species | Genome ID | Contigs | Length (bp) |
|---|---|---|---|---|
| Kpneumoniae | Klebsiella pneumoniae | 573.97486 | 23 | 5086217 |
| Pmirabilis | Proteus mirabilis | 584.3545 | 1 | 4111346 |
| Ecloacae | Enterobacter cloacae | 550.4936 | 4 | 4923695 |
| Salmonella | Salmonella enterica | 28901.40972 | 2 | 4738931 |
| Smarcescens | Serratia marcescens | 615.636 | 1 | 5140918 |
| Btheta | Bacteroides thetaiotaomicron | 818.2206 | 1 | 6611797 |
| Blongum | Bifidobacterium longum | 216816.107 | 1 | 2290145 |
| Efaecalis | Enterococcus faecalis | 1351.13415 | 3 | 2933933 |
| Cperfringens | Clostridium perfringens | 1502.467 | 1 | 3233135 |

### Table S4 Partition statistics of gene families on the 308-isolate graph

| Partition | Families | Mean frequency | Biological meaning |
|---|---|---|---|
| persistent | 3277 | 0.994 | Core housekeeping genes, stable backbone |
| shell | 6082 | 0.204 | Intermediate frequency, environmental adaptation |
| cloud | 12960 | 0.008 | Rare genes, mostly recent acquisitions |

Weighting families by these frequencies gives 3,277 × 0.994 + 6,082 × 0.204 + 12,960 × 0.008 ≈ 4,604 expected distinct families per isolate, consistent with the observed mean of about 4,766 genes per isolate once multi-copy genes are included.

### Table S5 Complete results of the real-read spike-in samples

These are exploratory feasibility measurements on a single real background, not a clinical validation, and no fixed abundance threshold is claimed as a clinical reliability boundary. The internal detection criterion is the pipeline's own signal-to-background rule and is reported descriptively.

| Sample | True abundance | Estimated abundance | Internal criterion met | Graph nodes | Linear nodes | Correct |
|---|---|---|---|---|---|---|
| mix_1000000 | 0.4969 | 0.4908 | Yes | 5698 | 3713 | 6/6 |
| mix_200000 | 0.1649 | 0.1636 | Yes | 5603 | 3704 | 6/6 |
| mix_50000 | 0.0471 | 0.0480 | Yes | 5310 | 3626 | 6/6 |
| mix_10000 | 0.0098 | 0.0113 | Yes | 4064 | 2890 | 3/6 |
| mix_3000 | 0.0030 | 0.0048 | Yes | 2599 | 1853 | 2/6 |
| mix_0 | 0 | 0.0018 | No | 1254 | 880 | n/a |

Across the five non-zero proportions there are 30 drug-level judgements (five proportions times six drugs), of which 23 are correct (23/30). The 18 correct calls at the three highest proportions are three proportions times six drugs (the same six drugs each time), not 18 independent clinical samples; the 0.0471 row therefore denotes six judgements on one spike-in condition, not an isolate-level rate. The 0.0471 proportion is reported as observed; because no clinical threshold is imposed, it is not reclassified against a 5% rule. The two lower proportions (0.0098 and 0.0030) show the loss of phenotype accuracy as target coverage falls, and the zero-proportion sample is correctly not flagged. This 23/30 real-read spike-in result is distinct from the 29/30 wgsim mock-community result shown in Figures S3–S4.

### Table S6 Complete node-level comparison of DLE and COA attribution

DLE has high precision and conservative recall; COA has high recall with reduced precision at intermediate and high abundance. The two converge in pure culture and at very low abundance, with differences concentrated in the 1%–50% abundance range. Recall here is node-level recall against the true target node set in pure culture; it measures whether genuinely target nodes are recovered, not whether the sample is independently confirmed to contain the target. Values above 0.97 are attained only by COA, whereas DLE recall stays near 0.52–0.75 at intermediate and high abundance.

| Sample (true abundance) | DLE precision | DLE recall | DLE F1 | COA precision | COA recall | COA F1 |
|---|---|---|---|---|---|---|
| ecoli_1 (1.0) | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| ecoli_0.5 (0.5) | 0.985 | 0.746 | 0.849 | 0.904 | 0.991 | 0.946 |
| ecoli_0.1 (0.1) | 0.989 | 0.528 | 0.688 | 0.903 | 0.981 | 0.941 |
| ecoli_0.05 (0.05) | 0.988 | 0.520 | 0.681 | 0.901 | 0.973 | 0.936 |
| ecoli_0.01 (0.01) | 0.988 | 0.475 | 0.642 | 0.983 | 0.610 | 0.753 |
| ecoli_0.001 (0.001) | 0.977 | 0.226 | 0.367 | 0.969 | 0.296 | 0.454 |
| ecoli_0 (0) | 0.543 | 0.007 | 0.014 | 0.726 | 0.026 | 0.050 |

On the wgsim mock communities, feeding these node-level outputs into the same standard model with depth normalisation gives DLE 29/30 correct phenotypes and COA 28/30; the node-F1 advantage does not translate into a phenotype advantage. These wgsim denominators differ from the 23/30 real-read spike-in total in Table S5.

### Table S6b Feasibility diagnostics of the constrained allocation

The constrained allocation is a box-constrained quadratic program solved by bisection on a Lagrange multiplier. The requested target is projected onto the feasible box \(0 \le t_j \le r_j\) before solving, so none of the seven problems is infeasible; when the request exceeds the available shared reads the upper bound binds and a residual remains. The diagnostics below record the clipping, residual and shared reads withheld from the target.

| Sample | Shared nodes | Raw target reads | Feasible upper bound | Clipping | Residual reads (fraction of request) | Shared nodes assigned zero (reads withheld) |
|---|---|---|---|---|---|---|
| ecoli_1 | 2,512 | 3,181,578 | 2,547,971 | Upper | 633,607 (19.91%) | 0 (0) |
| ecoli_0.5 | 3,051 | 1,592,967 | 1,331,226 | Upper | 261,741 (16.43%) | 0 (0) |
| ecoli_0.1 | 3,063 | 319,870 | 359,923 | None | 0 (0%) | 0 (0) |
| ecoli_0.05 | 3,067 | 161,099 | 238,028 | None | 0 (0%) | 0 (0) |
| ecoli_0.01 | 3,067 | 33,369 | 141,222 | None | 0 (0%) | 0 (0) |
| ecoli_0.001 | 2,758 | 4,740 | 118,992 | None | 0 (0%) | 0 (0) |
| ecoli_0 | 2,355 | 1,491 | 116,362 | None | 0 (0%) | 2,154 (113,140) |

Two high-abundance conditions hit the upper bound because the requested target mass exceeds the shared reads available; the residual (19.91% and 16.43% of the request) is the mass that cannot be placed on shared nodes and is not silently redistributed. In the negative control, 2,154 shared nodes (113,140 reads) are correctly assigned zero to the target and retained by the background.

### Table S7 Positioning of related methods relative to PanPath

Methods are grouped by pipeline, with numbers corresponding to the main-text references. The table states the inputs each method can observe and where its chain stops; it does not rank methods on a common dataset. Harmonised numerical comparisons run under the same protocol are reported in Table S19, whereas the cross-cohort literature values in Table S24 keep each study's own cohort, labels and protocol and are not re-scaled into the harmonised measurements.

| Method (ref.) | Source | Core idea | Endpoint task | Key difference from PanPath |
|---|---|---|---|---|
| PanTax [38] | Genome Res 2026, DOI:10.1101/gr.280858.125 | Pangenome graph + linear optimisation for strain-level abundance | Species classification and quantification | No resistance phenotype; PanPath reaches antibiotic-level phenotype |
| Argo [37] | Nat Commun 2025;16:1744 | Long-read overlap to label read clusters collectively | Species-level ARG attribution | Relies on long reads; PanPath targets short-read clinical samples |
| MetaCC [39] | Nat Commun 2023;14:6231 | Hi-C graph normalisation + Leiden binning | Metagenomic binning | Requires Hi-C data; focused on reconstruction rather than phenotype |
| Roary [24] | Bioinformatics 2015;31:3691 | CD-HIT + MCL for rapid pangenome clustering | Gene-family construction | High fragmentation; no annotation or clinical inference |
| Panaroo [25] | Genome Biol 2020;21:180 | Graph correction with paralog control for pangenomes | Gene-family construction | Ends at graph construction; no phenotype extension |
| ggCaller [26] | Genome Res 2023;33:1622 | Gene calling and clustering on a population de Bruijn graph | Graph-based gene annotation | Focused on gene calling; no clinical read phenotype chain |
| PanTA [27] | Genome Biol 2024;25:209 | Progressive clustering for high-speed pangenome resources | Gene-family construction | Emphasises speed; no downstream phenotype |
| PGAP2 [28] | Nat Commun 2025;16:9865 | Pangenome toolkit based on fine-grained feature networks | Gene-family construction | One-stop graphing; no clinical resistance chain |
| PhiGnet [30] | Nat Commun 2024;15:6601 | Statistics-informed graph network (evolutionary coupling + residue communities) | Protein function prediction | Protein residue graph, not sequence pangenome coordinates |
| GAT-GO [31] | Brief Bioinform 2022;23:bbab502 | Predicted structure + graph attention for GO annotation | Protein function prediction | Single-gene annotation; no clinical reads |
| FunGeneTyper [32] | Brief Bioinform 2024;25:bbae319 | Adapter + protein language model for scalable function classification | Protein function classification | Single-gene level; no community attribution or phenotype chain |
| HMD-ARG [33] | Microbiome 2021;9:40 | Hierarchical multi-task CNN for ARG annotation | ARG annotation | Limited short-read performance; no mixed-community attribution |
| DeepARG [34] | Microbiome 2018;6:23 | Homology distance + deep learning for ARG prediction | ARG annotation | Single-gene level; no target-species attribution |
| Davies et al. [21] | Micro Genom 2023;9:mgen001151 | Concordance evaluation of four short-read genotyping methods | Method benchmark | Evaluates existing tools; proposes no new framework |
| KMA [36] | BMC Bioinformatics 2018;19:307 | k-mer anchoring + ConClave multi-mapping resolution | Read alignment | Focused on alignment; no phenotype inference |

### Table S8 Probability calibration results (pooled, eight antibiotics)

These are pooled results on a 2,000-isolate sampling frame across eight antibiotics. The outer loop groups isolates by sequence type and the inner loop uses ordinary five-fold splits to fit the calibrator, so the inner folds are not sequence-type isolated; the calibrator is fitted only on training folds and never touches the samples it calibrates.

| View | Method | ECE | Brier |
|---|---|---|---|
| Graph | Uncalibrated | 0.0667 | 0.0895 |
| Graph | Platt | 0.0123 | 0.0802 |
| Graph | Isotonic | 0.0154 | 0.0807 |
| Linear | Uncalibrated | 0.1293 | 0.1721 |
| Linear | Platt | 0.0369 | 0.1339 |
| Linear | Isotonic | 0.0552 | 0.1374 |

Platt scaling reduces the pooled graph ECE from 0.0667 to 0.0123 and Brier from 0.0895 to 0.0802. Calibration does not improve every task: for meropenem the graph average precision moves from 0.1694 uncalibrated to 0.1396 after Platt and 0.0921 after isotonic calibration, showing that correcting the probability scale can lower a ranking metric on a rare endpoint.

### Table S9 Detection limit and phenotype accuracy on dense abundance gradients

At one million total reads under ideal simulated conditions, most gradients from 0.8% abundance give 6/6 phenotypes, with 5/6 arising from single-point random-downsampling fluctuation. These ideal-simulation values are not comparable to the real-read results in Table S5, where sequencing error, GC bias and a complex background raise the proportion at which all six calls are correct.

| True abundance | Estimated abundance | Detected | Node precision | Phenotypes correct |
|---|---|---|---|---|
| 0.005 | 0.0056 | Yes | 0.862 | 5/6 |
| 0.008 | 0.0084 | Yes | 0.875 | 6/6 |
| 0.012 | 0.0126 | Yes | 0.890 | 6/6 |
| 0.015 | 0.0153 | Yes | 0.893 | 6/6 |
| 0.020 | 0.0207 | Yes | 0.898 | 5/6 |
| 0.030 | 0.0303 | Yes | 0.904 | 6/6 |
| 0.040 | 0.0401 | Yes | 0.905 | 6/6 |
| 0.050 | 0.0503 | Yes | 0.907 | 5/6 |

### Table S10 Anchoring efficiency and scalability benchmark

| Reads | Anchoring time (s) | Peak RSS (MB) | Nodes hit |
|---|---|---|---|
| 100,000 | 0.31 | 149 | 5,278 |
| 300,000 | 0.61 | 228 | 5,384 |
| 500,000 | 0.96 | 303 | 5,393 |
| 1,000,000 | 1.78 | 499 | 5,434 |
| 2,000,000 | 3.38 | 886 | 5,460 |

Anchoring time grows nearly linearly with read count, and node count is close to saturation at 100k reads; as a control, the MMseqs all-versus-all scheme at the same scale takes 553.7 seconds. Node-representative plus minimap2 handles clinical samples in real time on an ordinary workstation.

### Table S11 Anchoring robustness under different sequencing error rates and read lengths

At a fixed 300,000 reads, true-node coverage stays between 0.958 and 0.974 across all nine conditions, with false-positive nodes never exceeding ten.

| Error rate | Read length | Nodes hit | True-node coverage | False-positive nodes | Mean identity | Specific-read fraction |
|---|---|---|---|---|---|---|
| 0.005 | 100 | 5399 | 0.9738 | 9 | 0.9024 | 0.3298 |
| 0.005 | 150 | 5375 | 0.9711 | 0 | 0.8607 | 0.3680 |
| 0.005 | 250 | 5303 | 0.9577 | 2 | 0.8310 | 0.3957 |
| 0.010 | 100 | 5393 | 0.9731 | 7 | 0.8862 | 0.3195 |
| 0.010 | 150 | 5383 | 0.9720 | 3 | 0.8361 | 0.3642 |
| 0.010 | 250 | 5321 | 0.9608 | 3 | 0.8008 | 0.3927 |
| 0.020 | 100 | 5377 | 0.9696 | 10 | 0.8577 | 0.2965 |
| 0.020 | 150 | 5387 | 0.9718 | 8 | 0.7914 | 0.3524 |
| 0.020 | 250 | 5337 | 0.9633 | 5 | 0.7428 | 0.3882 |

### Table S12 Summary of system-component ablations

Values are means over three random seeds, with standard deviations in parentheses.

**A. Node functional annotation (308-isolate graph, robust normalisation)**

| Configuration | micro-F1 | macro-F1 | micro-AUPRC | macro-AUPRC |
|---|---|---|---|---|
| Full model | 0.685 (0.006) | 0.444 (0.002) | 0.777 (0.009) | 0.596 (0.012) |
| Co-occurrence removed | 0.692 (0.007) | 0.453 (0.019) | 0.778 (0.005) | 0.617 (0.019) |
| Graph fusion removed | 0.674 (0.012) | 0.376 (0.009) | 0.752 (0.009) | 0.551 (0.013) |
| ESM sequence only | 0.807 (0.004) | 0.604 (0.019) | 0.896 (0.004) | 0.753 (0.006) |

**B. Set aggregation strategy (set version)**

| Configuration | micro-F1 | macro-F1 | mAP |
|---|---|---|---|
| Gated PMA | 0.908 (0.007) | 0.870 (0.008) | 0.941 (0.008) |
| Simple mean | 0.815 (0.049) | 0.758 (0.035) | 0.830 (0.013) |
| ESM simple mean | 0.794 | 0.773 | 0.833 |

**C. Node annotation loss function (308-isolate graph, WP2 annotation task)**

The same full PanPathEncoder, fixed split and hyperparameters are used; only the loss changes, with unlabelled positions ignored. This is a node-level annotation comparison, not a full-cohort phenotype loss.

| Loss | micro-F1 | macro-F1 | micro-AUPRC | macro-AUPRC |
|---|---|---|---|---|
| Focal | 0.565 (0.047) | 0.230 (0.101) | 0.660 (0.053) | 0.427 (0.073) |
| Standard BCE | 0.517 (0.028) | 0.133 (0.019) | 0.609 (0.027) | 0.368 (0.031) |

**D. Depth normalisation (gentamicin resistance probability)**

| Target abundance | Normalised | Not normalised |
|---|---|---|
| 0.01 | 0.287 | 0.015 |
| 0.05 | 0.837 | 0.351 |
| 0.10 | 0.742 | 0.186 |
| 0.50 | 0.963 | 0.015 |

**Why ESM-only can exceed the full model in panel A.** Panel A scores node-level functional annotation on the 308-isolate graph, not cohort phenotype prediction. For this task the ESM sequence embedding is the most direct signal, because a node's own protein sequence largely determines its functional label. Adding graph fusion and co-occurrence in the full model regularises and partly dilutes that direct sequence signal, so the ESM-only configuration scores higher on this annotation metric. This is a property of the node-annotation encoder and does not contradict the phenotype results, which use a family-presence logistic regression under a different task and evaluation.

The ablations indicate a clear division of labour: protein sequence carries node annotation, gated PMA carries set aggregation, graph fusion and focal loss improve rare labels, and depth normalisation restores low-abundance recall.

### Table S13 Robustness to label noise

Training labels are randomly flipped at the given proportion while test labels stay clean; values are means over three noise seeds.

| Noise fraction | Mean AUPRC | Mean AUROC |
|---|---|---|
| 0% | 0.7163 | 0.8740 |
| 5% | 0.6270 | 0.8193 |
| 10% | 0.5793 | 0.7648 |
| 20% | 0.4707 | 0.6941 |
| 30% | 0.4221 | 0.6396 |

Performance falls nearly linearly with noise, and at 30% label flipping AUROC remains above chance, so the model tolerates the mislabelling found in real databases to some degree.

### Table S14 EUCAST v15.0 MIC breakpoint table and complete agar-dilution results

**A. Breakpoint table (Enterobacterales, mg/L)**

Chloramphenicol is omitted because EUCAST v15.0 gives it only an annotation and screening cut-off, not a routine clinical breakpoint. The intermediate band (I) and the technical-uncertainty area (ATU) are tracked separately below.

| Liverpool antibiotic | Corresponding internal column | S ≤ | R > |
|---|---|---|---|
| amoxicillin | amoxicillin | 8 | 8 |
| amoxicillin_clavulanic_acid | amoxycillin_clavulanic_acid | 8 | 8 |
| cefepime | cefepime | 1 | 4 |
| ceftazidime | ceftazidime | 1 | 4 |
| ciprofloxacin | ciprofloxacin | 0.25 | 0.5 |
| gentamicin | gentamicin | 2 | 2 |
| meropenem | meropenem | 2 | 8 |

**B. Label-conversion counts**

"I-band" records fall in the intermediate susceptibility band (susceptible at increased exposure); "ATU" records fall in the technical-uncertainty area. The two are distinct categories and are excluded under a fixed priority rule so that no record is counted twice.

| Antibiotic | Total n | S | R | I-band | ATU | Resistance rate |
|---|---|---|---|---|---|---|
| amoxicillin | 544 | 66 | 478 | 0 | 0 | 0.879 |
| amoxicillin_clavulanic_acid | 450 | 59 | 391 | 0 | 0 | 0.869 |
| cefepime | 722 | 473 | 205 | 44 | 0 | 0.302 |
| ceftazidime | 721 | 440 | 212 | 69 | 0 | 0.325 |
| ciprofloxacin | 703 | 430 | 266 | 0 | 7 | 0.382 |
| gentamicin | 532 | 355 | 177 | 0 | 0 | 0.333 |
| meropenem | 711 | 687 | 14 | 10 | 0 | 0.020 |

**C. External validation on MIC-converted labels (graph versus linear)**

| Antibiotic | Species-wide library AUROC | Species-wide library AUPRC | Species-wide library balAcc | MG1655 workflow AUROC | MG1655 workflow AUPRC | MG1655 workflow balAcc |
|---|---|---|---|---|---|---|
| amoxicillin | 0.805 | 0.963 | 0.768 | 0.615 | 0.919 | 0.549 |
| amoxycillin_clavulanic_acid | 0.679 | 0.925 | 0.595 | 0.360 | 0.824 | 0.373 |
| cefepime | 0.887 | 0.791 | 0.746 | 0.783 | 0.566 | 0.720 |
| ceftazidime | 0.920 | 0.864 | 0.856 | 0.813 | 0.639 | 0.745 |
| ciprofloxacin | 0.935 | 0.926 | 0.877 | 0.924 | 0.896 | 0.866 |
| gentamicin | 0.876 | 0.829 | 0.801 | 0.712 | 0.461 | 0.656 |
| meropenem | 0.866 | 0.487 | 0.774 | 0.743 | 0.122 | 0.641 |

After removing the unsupported chloramphenicol row, the arithmetic mean of the seven remaining graph AUPRC values is 0.8265 versus 0.6323 for the linear values. This is a row-deletion sensitivity summary for the harmonised subset.

**S14 (continued). Same-isolate disk–MIC label overlap.** The discordance compares two reference labels on the same isolate; the two directions are counted separately because they point different ways.

| Task | Same-isolate pairs | Disk S, MIC R | Disk R, MIC S | Discordance |
|---|---|---|---|---|
| AMC | 444 | 116 | 7 | 27.7% |
| CIP | 681 | 14 | 12 | 3.8% |
| GEN | 528 | 41 | 1 | 8.0% |
| MEM | 636 | 1 | 100 | 15.9% |

AMC and MEM show strong, opposite asymmetries; these are label-method differences rather than model errors, and neither label is assumed correct by default.

### Table S15 Literature values for the graph-construction pipeline (non-harmonised, for positioning only)

| Method | Source | Dataset | Reported values |
|---|---|---|---|
| PGAP2 | Nat Commun 2025 | 16 threshold simulations + E. coli gold standard | Simulation ARI 0.9997; E. coli accuracy 0.9932 (Panaroo 0.9917); 1,000 genomes in 6 min, about 23x faster than Roary at roughly 1/3 memory |
| PanTA | Genome Biol 2024;25:209 | Sp600/Pa800/Kp1500 | Over 10x faster than Panaroo and about 15x faster than Roary on larger datasets; Kp1500 memory 5.1 GB (Panaroo 11.8 GB, Roary 22.4 GB) |
| ggCaller | Genome Res 2023;33:1622 | Full E. coli set | Total COGs: ggCaller 17,418, Panaroo 17,908, PEPPAN 22,043, Roary 30,176 |

### Table S16 Literature values for the annotation pipeline (CAFA/PDB protocol, ontology differs from local)

| Method | Source | Dataset | Reported values |
|---|---|---|---|
| PhiGnet | Nat Commun 2024;15:6601 | Independent EC/GO test set | EC Fmax 0.88, AUPRC 0.89; GO AUPRC 0.70, Fmax 0.80 |
| GAT-GO | Brief Bioinform 2022;23:bbab502 | CAFA3 | Fmax: MFO 0.633, BPO 0.492, CCO 0.547 |

### Table S17 Literature values for the clinical inference pipeline (cohort protocols differ, for positioning only)

| Method | Source | Dataset | Reported values |
|---|---|---|---|
| KmerResistance/ABRicate/ARIBA/SRST2 | Micro Genom 2023;9:mgen001151 | 3,079 simulated + 1,818 real E. coli | Accuracy 99.9%/99.2%/90.4%/68.5% |
| KMA, CARD-RGI | Detection-limit comparison 2024 | Agri-food simulated gradients | Reliable detection from about 5x target coverage (about 0.4% of 40M reads); SRST2 still reports non-target genes at high coverage |
| Argo | Nat Commun 2025;16 | Long-read mixed communities | Misclassification rate HQ 0.19%, LQ 0.09% |
| FunGeneTyper | Brief Bioinform 2024;25:bbae319 | 297 experimentally confirmed ARGs | F1: human gut 0.695, wastewater 0.607, soil 0.545 |
| HMD-ARG | Microbiome 2021;9:40 | Same benchmark | F1: human gut 0.549, wastewater 0.459, soil 0.512 |
| DeepARG | Microbiome 2018;6:23 | Same benchmark | F1: human gut 0.515, wastewater 0.259, soil 0.161 |

The values in Tables S15–S17 come from the original papers, with datasets, splits, labels and metrics all differing, so they cannot be compared directly with the harmonised measurements in Table S19; they serve only to locate the PanPath components within the method landscape.

### Table S18 Flat-library input check and external ST stratification

The flat check compares an edge-free representation against the matrix the classifier reads and confirms the input form; it is derived from the same family calls and is not an independent prediction experiment.

External ST stratification. The record counts below are label records across the eight disk antibiotics (5,611 records from 735 evaluable isolates), not isolate counts. The novel-ST stratum covers 39 isolates, with 31–39 isolates per antibiotic and as few as three in one class.

| Stratum | View | Records | Mean AUROC | Mean AUPRC | Balanced accuracy |
|---|---|---|---|---|---|
| Novel ST | Graph | 292 | 0.785 | 0.774 | 0.704 |
| Novel ST | Linear | 292 | 0.568 | 0.635 | 0.553 |
| Shared ST | Graph | 5,143 | 0.835 | 0.763 | 0.766 |
| Shared ST | Linear | 5,143 | 0.640 | 0.517 | 0.628 |
| ST unknown | Graph | 176 | 0.821 | 0.738 | 0.758 |
| ST unknown | Linear | 176 | 0.676 | 0.614 | 0.655 |

At collection the 762 sequenced isolates comprise 736 with an assigned sequence type (696 shared ST, 40 novel ST) and 26 untyped; among the 735 evaluable isolates the counts are 673 shared, 39 novel and 23 untyped, totalling 735. The training set contains 915 STs, 110 of which overlap the external cohort. Given the small novel-ST cells, the 0.774 AUPRC is treated as exploratory.

**S18 (continued). Per-task disk-diffusion counts at the fixed 0.5 threshold.** Hits and misses use the disk R label; the average-precision columns do not depend on that threshold.

| Task | Total | R | Expanded AP | Single-strain AP | Hits | Misses | Sensitivity |
|---|---|---|---|---|---|---|---|
| AMC | 724 | 491 | 0.872 | 0.742 | 332 | 159 | 67.6% |
| AMP | 719 | 649 | 0.982 | 0.955 | 568 | 81 | 87.5% |
| FOX | 718 | 117 | 0.393 | 0.307 | 44 | 73 | 37.6% |
| CIP | 721 | 275 | 0.915 | 0.888 | 233 | 42 | 84.7% |
| ETP | 697 | 163 | 0.900 | 0.355 | 123 | 40 | 75.5% |
| GEN | 731 | 182 | 0.887 | 0.400 | 151 | 31 | 83.0% |
| MEM | 667 | 120 | 0.376 | 0.193 | 10 | 110 | 8.3% |
| TZP | 634 | 191 | 0.852 | 0.368 | 136 | 55 | 71.2% |

**S18 (continued). Paired expanded–single-reference AP differences and grouped bootstrap intervals.** Differences are the per-task expanded-workflow AP minus the single-reference AP from the table above; intervals use 5,000 ST-group resamples (seed 20261222) over a deterministically ordered set of 170 ST groups, with untyped isolates treated as singleton groups. Re-running the resampling under different `PYTHONHASHSEED` values returns the identical intervals.

| Task | n | AP difference | 95% CI (ST-group bootstrap) |
|---|---|---|---|
| AMC | 724 | +0.130 | [+0.065, +0.167] |
| AMP | 719 | +0.027 | [+0.016, +0.056] |
| FOX | 718 | +0.086 | [+0.008, +0.159] |
| CIP | 721 | +0.027 | [−0.031, +0.071] |
| ETP | 697 | +0.545 | [+0.392, +0.640] |
| GEN | 731 | +0.487 | [+0.385, +0.548] |
| MEM | 667 | +0.183 | [+0.115, +0.295] |
| TZP | 634 | +0.484 | [+0.290, +0.564] |

The macro-mean AP is 0.7721 for the expanded workflow and 0.5259 for the single-reference workflow, a difference of +0.2461. The macro-difference interval is [+0.1945, +0.2692] under ST-group resampling and [+0.2193, +0.2680] under isolate resampling. Seven of the eight per-task intervals exclude zero; the ciprofloxacin interval spans zero. The ertapenem, gentamicin and piperacillin/tazobactam differences together account for about 77% of the sum of the eight differences, while the mean difference across the remaining five tasks is +0.091. Meropenem retains a sensitivity of 8.3% (10 of 120 resistant isolates detected) at the fixed threshold, alongside a specificity of 98.35%.

### Table S19 Complete assembly–annotation–RGI route comparison

Runtime (seconds) and peak memory (GB), 8 threads:

| Target abundance | PanPath (s) | megahit (s) | prokka (s) | RGI (s) | Assembly total (s) | Speed-up | Peak memory (GB) |
|---|---|---|---|---|---|---|---|
| 1.0 | 16.0 | 370.3 | 173.5 | 65.5 | 609.4 | 38.0 | 0.94 |
| 0.5 | 12.9 | 604.4 | 305.3 | 160.8 | 1,070.5 | 82.8 | 4.38 |
| 0.1 | 10.4 | 1,115.3 | 1,217.6 | 374.0 | 2,706.9 | 260.3 | 3.04 |
| 0.05 | 9.4 | 1,012.1 | 991.5 | 311.6 | 2,315.3 | 245.3 | 4.55 |
| 0.01 | 8.5 | 1,349.0 | 1,022.0 | 323.3 | 2,694.3 | 315.5 | 3.67 |
| 0.001 | 8.2 | 1,037.4 | 1,096.7 | 307.1 | 2,441.3 | 297.0 | 3.30 |

AMR recall retention (referenced to each route's full-abundance hits):

| Target abundance | PanPath hits | PanPath retention | RGI hits | RGI retention |
|---|---|---|---|---|
| 1.0 | 9 | 1.000 | 23 | 1.000 |
| 0.5 | 16 | 1.000 | 30 | 1.000 |
| 0.1 | 16 | 1.000 | 38 | 0.696 |
| 0.05 | 16 | 1.000 | 33 | 0.652 |
| 0.01 | 16 | 1.000 | 33 | 0.609 |
| 0.001 | 12 | 0.556 | 33 | 0.609 |

The increase in PanPath hits at low abundance comes from AMR nodes of the background species in the mixed community; retention counts only the nine AMR nodes of the source strain at full abundance. The RGI rerun uses `--num_threads 8` (`rgi main` does not support `--threads`).

### Table S20 Complete per-antibiotic CV in *K. pneumoniae*

The two columns previously labelled AUPRC were in fact AUROC values; the corrected table reports both metrics separately. Amikacin is a KP endpoint and is not among the 33 E. coli columns, so the ten KP antibiotics do not all overlap with the E. coli panel.

| Antibiotic | n | G AUROC | G AUPRC | L AUROC | L AUPRC | G F1 | L F1 |
|---|---|---|---|---|---|---|---|
| ciprofloxacin | 255 | 0.913 | 0.951 | 0.721 | 0.840 | 0.881 | 0.734 |
| gentamicin | 236 | 0.774 | 0.666 | 0.600 | 0.424 | 0.615 | 0.477 |
| meropenem | 242 | 0.862 | 0.754 | 0.671 | 0.403 | 0.684 | 0.370 |
| cefepime | 245 | 0.884 | 0.900 | 0.560 | 0.624 | 0.848 | 0.584 |
| ceftazidime | 124 | 0.922 | 0.979 | 0.500 | 0.805 | 0.912 | 0.651 |
| amikacin | 256 | 0.910 | 0.789 | 0.802 | 0.510 | 0.710 | 0.614 |
| trimethoprim/sulfamethoxazole | 221 | 0.903 | 0.938 | 0.593 | 0.705 | 0.854 | 0.608 |
| ertapenem | 199 | 0.809 | 0.767 | 0.692 | 0.535 | 0.625 | 0.443 |
| piperacillin/tazobactam | 227 | 0.827 | 0.874 | 0.661 | 0.670 | 0.776 | 0.672 |
| levofloxacin | 205 | 0.820 | 0.888 | 0.816 | 0.868 | 0.740 | 0.764 |
| **Mean** |  | 0.862 | 0.851 | 0.662 | 0.638 | 0.765 | 0.592 |

The graph wins AUPRC 10/10, with a mean gain of +0.212 in this historical cohort-wide reference analysis. The grouping contained 105 known STs plus 22 ST-missing isolates (106 grouping units), and grouped CV was partitioned by lineage group. This pre-P0-12 analysis used shared cohort-wide family construction; the strict fold-specific database rebuild is reported in Table S54.

### Table S21b Per-task paired differences for fixed neighbourhood features (average precision)

The decomposition file stores task-level summaries but no per-isolate predictions for the hop branches, so the eight related tasks are not independent replicates and no per-isolate paired interval can be constructed; the values are descriptive and use the same fixed filter as main-text Table 5.

| Task | Direct AP | One-hop paired difference | One- and two-hop paired difference |
|---|---|---|---|
| ampicillin | 0.9297 | −0.00299 | −0.00525 |
| ceftazidime | 0.6550 | −0.02270 | −0.04317 |
| ciprofloxacin | 0.8596 | −0.00584 | −0.01009 |
| gentamicin | 0.7371 | −0.00927 | −0.01750 |
| imipenem | 0.6775 | −0.00472 | −0.00724 |
| meropenem | 0.1693 | −0.01624 | −0.02937 |
| tetracycline | 0.9547 | −0.00317 | −0.00558 |
| trimethoprim | 0.7474 | −0.00340 | −0.00682 |

The one-hop paired differences range from −0.02270 to −0.00299 and the one- and two-hop differences from −0.04317 to −0.00525, matching the main-text mean differences of −0.0085 and −0.0156.

### Table S21 Paired inference for the graph–linear AUPRC difference across 33 antibiotics

The percentile bootstrap interval and empirical one-sided proportion are computed from the same 800 paired resamples (seed 20261220). The empirical proportion is the added-one count of non-positive paired differences, \((1+\#\{d^{(b)}\le0\})/801\), and is not interpreted as a two-sided test.

| Antibiotic | n | AUPRC diff 95% CI | Empirical proportion |
|---|---|---|---|
| amoxicillin | 1241 | [0.178, 0.239] | 0.0012 |
| amoxicillin/clavulanic acid | 4406 | [0.209, 0.265] | 0.0012 |
| amoxycillin_clavulanic_acid | 345 | [-0.017, 0.111] | 0.0774 |
| ampicillin | 7177 | [0.162, 0.191] | 0.0012 |
| ampicillin/sulbactam | 725 | [0.059, 0.137] | 0.0012 |
| aztreonam | 1756 | [0.140, 0.212] | 0.0012 |
| cefazolin | 987 | [0.056, 0.111] | 0.0012 |
| cefepime | 1742 | [0.164, 0.248] | 0.0012 |
| cefotaxime | 7269 | [0.357, 0.405] | 0.0012 |
| cefotaxime/clavulanic acid | 540 | [0.053, 0.147] | 0.0012 |
| cefoxitin | 1720 | [0.271, 0.352] | 0.0012 |
| ceftazidime | 7633 | [0.354, 0.409] | 0.0012 |
| ceftazidime/clavulanic acid | 539 | [0.081, 0.208] | 0.0012 |
| ceftriaxone | 1051 | [0.131, 0.210] | 0.0012 |
| cefuroxime | 4678 | [0.275, 0.350] | 0.0012 |
| cephalothin | 441 | [0.049, 0.095] | 0.0012 |
| chloramphenicol | 1326 | [0.193, 0.258] | 0.0012 |
| ciprofloxacin | 7966 | [0.117, 0.153] | 0.0012 |
| doxycycline | 556 | [0.083, 0.158] | 0.0012 |
| ertapenem | 1098 | [0.273, 0.413] | 0.0012 |
| gentamicin | 7934 | [0.483, 0.534] | 0.0012 |
| imipenem | 2307 | [0.358, 0.499] | 0.0012 |
| kanamycin | 600 | [0.037, 0.100] | 0.0012 |
| levofloxacin | 959 | [0.021, 0.066] | 0.0012 |
| meropenem | 6471 | [0.094, 0.249] | 0.0012 |
| nalidixic acid | 1769 | [0.141, 0.200] | 0.0012 |
| piperacillin/tazobactam | 6406 | [0.276, 0.361] | 0.0012 |
| streptomycin | 973 | [0.093, 0.149] | 0.0012 |
| sulfamethoxazole | 388 | [0.167, 0.300] | 0.0012 |
| tetracycline | 1550 | [0.114, 0.164] | 0.0012 |
| tobramycin | 1666 | [0.318, 0.415] | 0.0012 |
| trimethoprim | 1225 | [0.274, 0.362] | 0.0012 |
| trimethoprim/sulfamethoxazole | 4741 | [0.248, 0.295] | 0.0012 |

Thirty-two of the 33 percentile intervals exclude zero; the interval for amoxycillin_clavulanic_acid (n=345) spans zero. The empirical proportion is bounded below by 1/801 = 0.001248. The 33 tasks share the same isolates and are not independent replicates, so the intervals are reported as effect-size summaries rather than as a multiplicity-adjusted family of tests.

### Table S22 Label-shuffled negative control (1,500-isolate subset, graph view)

| Antibiotic | Positive rate | Real AUROC | Real AUPRC | Shuffled AUROC | Shuffled AUPRC |
|---|---|---|---|---|---|
| ciprofloxacin | 0.306 | 0.942 | 0.873 | 0.562 | 0.373 |
| gentamicin | 0.157 | 0.924 | 0.705 | 0.454 | 0.146 |
| ceftazidime | 0.145 | 0.874 | 0.570 | 0.482 | 0.148 |
| ampicillin | 0.619 | 0.931 | 0.959 | 0.517 | 0.637 |
| meropenem | 0.018 | 0.740 | 0.046 | 0.415 | 0.023 |
| trimethoprim/sulfamethoxazole | 0.426 | 0.920 | 0.876 | 0.475 | 0.428 |
| tetracycline | 0.724 | 0.827 | 0.922 | 0.535 | 0.764 |
| amoxicillin/clavulanic acid | 0.310 | 0.680 | 0.464 | 0.486 | 0.310 |

After shuffling, AUROC falls everywhere to 0.415–0.562 (chance level 0.5), and shuffled AUPRC converges to the positive rate (e.g. ampicillin 0.637 ≈ 0.619, tetracycline 0.764 ≈ 0.724). Three shuffles per antibiotic are averaged; subset seed 77, LR uses liblinear with sparse CSR. The MG1655 single-strain linear reference likewise returns to chance (e.g. shuffled ciprofloxacin AUROC 0.461). This control tests whether the model fits accidental label–feature combinations. Because lineage, submitting laboratory, sampling year and antibiotic-panel composition are preserved under permutation, associations carried by these structures lie outside its scope, as do the residual confounders that ST grouping cannot fully remove.

### Table S23 Complete anchoring statistics for real raw reads from the external cohort (76 isolates, mean ± s.d.)

| Metric | Real raw reads | wgsim simulation |
|---|---|---|
| Graph nodes hit | 5,339.9 ± 233.1 | 5,180.6 ± 212.4 |
| Linear nodes hit | 3,706.4 ± 70.1 | 3,698.3 ± 70.9 |
| Graph reads hit | 3,390,933 ± 1,046,248 | 254,101 ± 13,336 |
| Graph mean identity | 0.893 ± 0.013 | 0.839 ± 0.012 |
| Graph node Jaccard | 0.969 ± 0.007 | — |
| Graph node real recall | 0.969 ± 0.007 | — |
| Linear node Jaccard | 0.998 ± 0.002 | — |
| Linear node real recall | 0.998 ± 0.002 | — |

Real reads were retrieved as paired Illumina runs through ENA, with R1+R2 anchored directly without assembly or simulation. Graph node Jaccard compares the hit node sets of real and wgsim on the same isolate. Full per-isolate data are in data/05_results/wp15_real_reads/real_vs_wgsim_per_isolate.csv, and run mappings in real_reads/ena_run_map.csv.

**How real and simulated reads differ.** The wgsim reads used for the main results are uniform 150-bp reads at a fixed 1% substitution error and a controlled ~8.7-fold depth, with no GC bias, adapter contamination or instrument-specific quality profile. Real Illumina runs vary in depth and quality, carry GC and adapter effects and include complex background, reflected in the higher read-hit counts and identity differences above. The node Jaccard (0.969 graph, 0.998 linear) shows the two inputs recover nearly the same coordinate set on these isolates, supporting the simulated-read results as a controlled comparison, but the main internal and external analyses remain simulated-read studies. The broader real-read evaluation on the 94-sample Liverpool set is reported separately and is not pooled with the simulated results.

### Table S24 Same-endpoint comparison with prior *E. coli* resistance-prediction studies

Both studies predict the same binary endpoint (resistant vs susceptible) from whole-genome data but use their own cohorts, labels and protocols. Their reported numbers are operating-point metrics (accuracy, precision, recall, F1); they are not curve areas and are not re-scaled into the harmonised measurements.

| Study | Observable inputs | Test objects and protocol | Reported operating-point result |
|---|---|---|---|
| Moradigaravand et al. 2018 [17] | Gene presence/absence, population structure, isolation year, core polymorphism | 1,936 E. coli, 11 antibiotics, held-out split; gradient-boosted decision trees | Mean accuracy 0.91 (range 0.81–0.97); population structure alone 0.79; best models use gene presence on all 11 |
| Do et al. (PanKA) 2024 [18] | Gene presence matrix, AMR protein k-mer, core gene amino-acid variants | E. coli and K. pneumoniae, 20 antibiotics, LightGBM; PanTA progressive mode integrates query genomes into the pangenome | Higher F1 than k-mer and PanPred on 9 of 11 E. coli endpoints; the progressive pangenome step is a transductive component absent from the frozen PanPath reference |

The two studies differ from PanPath in cohort size, antibiotic panel and reference construction, so the table states what each method can observe rather than ranking them on a shared number. PanPath uses a frozen independent reference: none of the 308 construction genomes matches a CV-cohort accession, and the reverse BioSample check detects no shared accession among the 4,261 isolates with a non-empty BioSample (Tables S25–S25b), whereas PanKA's progressive pangenome includes the query genome.

### Table S25 Reference–cohort overlap audit

| Quantity | Count |
|---|---|
| Construction genomes (independent NCBI complete genomes) | 308 |
| CV cohort genomes | 9,412 |
| Construction genomes found anywhere in BV-BRC | 133 |
| Construction genomes inside the CV cohort | 0 |
| Transductive test genomes used in reference construction | 0 |

Two routes check reference–cohort independence. The genome-accession route compares the 308 construction genomes directly against the 9,412 CV-cohort accessions: 133 construction genomes are retrievable elsewhere in BV-BRC, but none matches a CV-cohort genome, so no construction genome enters the CV cohort and the reference is a frozen independent one rather than a transductive setting (machine-readable report in reference_independence.json; reproducible through verify_reference_independence.py). The reverse BioSample route can be evaluated only for the 4,261 isolates with a non-empty accession: no shared BioSample accession was detected among these 4,261 evaluable records, and overlap could not be assessed through this identifier for the remaining 5,151 isolates.

### Table S25b Cohort accession matching status

The 9,412 CV isolates split into three matching states against the accession records.

| Matching state | Isolates |
|---|---|
| Non-empty BioSample accession | 4,261 |
| Genome id present but no BioSample | 4,322 |
| No identifier found in accession records | 829 |
| Total | 9,412 |

The zero-overlap conclusion applies to the 4,261 isolates with a non-empty BioSample; the 5,151 isolates without a resolvable BioSample (4,322 + 829) cannot be tested for overlap by that route.

### Table S25c Mean AP difference across nested evaluation strata

Moved from the main text to keep the manuscript's display items focused on the primary findings; the underlying comparison is the same fixed grouped-CV pipeline under different evaluation strata.

| Evaluation stratum | Tasks | Mean AP difference | 95% interval |
|---|---|---|---|
| Full cohort, all tasks | 33 | +0.216 | [+0.196, +0.239] |
| Full cohort, common tasks | 32 | +0.220 | [+0.200, +0.243] |
| BioSample-auditable subset | 32 | +0.173 | [+0.153, +0.195] |
| Known-ST isolates only | 33 | +0.217 | point estimate |

The advantage shrinks on the independently auditable subset but keeps the same sign and ordering on every stratum. AP, average precision.

### Table S26 Complete fixed-threshold confusion counts for the expanded workflow (internal grouped CV)

Counts use the fixed 0.5 threshold on out-of-fold probabilities and are ordered by balanced accuracy. R denotes the number of resistant isolates; TP, FP, TN and FN are the four confusion cells.

| Antibiotic | n | R | TP | FP | TN | FN | Sensitivity | Specificity | Balanced accuracy |
|---|---|---|---|---|---|---|---|---|---|
| amoxycillin_clavulanic_acid | 345 | 185 | 109 | 76 | 84 | 76 | 0.589 | 0.525 | 0.557 |
| cefotaxime/clavulanic acid | 540 | 295 | 152 | 93 | 152 | 143 | 0.515 | 0.620 | 0.568 |
| meropenem | 6471 | 100 | 24 | 49 | 6322 | 76 | 0.240 | 0.992 | 0.616 |
| ceftazidime/clavulanic acid | 539 | 136 | 49 | 50 | 353 | 87 | 0.360 | 0.876 | 0.618 |
| levofloxacin | 959 | 768 | 595 | 90 | 101 | 173 | 0.775 | 0.529 | 0.652 |
| kanamycin | 600 | 477 | 414 | 60 | 63 | 63 | 0.868 | 0.512 | 0.690 |
| ampicillin/sulbactam | 725 | 507 | 368 | 72 | 146 | 139 | 0.726 | 0.670 | 0.698 |
| cefazolin | 987 | 827 | 762 | 83 | 77 | 65 | 0.921 | 0.481 | 0.701 |
| streptomycin | 973 | 736 | 664 | 115 | 122 | 72 | 0.902 | 0.515 | 0.708 |
| piperacillin/tazobactam | 6406 | 504 | 232 | 231 | 5671 | 272 | 0.460 | 0.961 | 0.711 |
| amoxicillin/clavulanic acid | 4406 | 1481 | 881 | 507 | 2418 | 600 | 0.595 | 0.827 | 0.711 |
| doxycycline | 556 | 440 | 389 | 51 | 65 | 51 | 0.884 | 0.560 | 0.722 |
| cefepime | 1742 | 491 | 278 | 126 | 1125 | 213 | 0.566 | 0.899 | 0.733 |
| cefuroxime | 4678 | 712 | 439 | 435 | 3531 | 273 | 0.617 | 0.890 | 0.753 |
| aztreonam | 1756 | 618 | 375 | 102 | 1036 | 243 | 0.607 | 0.910 | 0.759 |
| cefoxitin | 1720 | 486 | 323 | 150 | 1084 | 163 | 0.665 | 0.878 | 0.772 |
| sulfamethoxazole | 388 | 199 | 157 | 44 | 145 | 42 | 0.789 | 0.767 | 0.778 |
| ertapenem | 1098 | 234 | 144 | 36 | 828 | 90 | 0.615 | 0.958 | 0.787 |
| tobramycin | 1666 | 383 | 269 | 126 | 1157 | 114 | 0.702 | 0.902 | 0.802 |
| imipenem | 2307 | 138 | 86 | 17 | 2152 | 52 | 0.623 | 0.992 | 0.808 |
| amoxicillin | 1241 | 767 | 640 | 94 | 380 | 127 | 0.834 | 0.802 | 0.818 |
| cephalothin | 441 | 302 | 259 | 29 | 110 | 43 | 0.858 | 0.791 | 0.824 |
| trimethoprim | 1225 | 540 | 424 | 78 | 607 | 116 | 0.785 | 0.886 | 0.836 |
| ceftazidime | 7633 | 1205 | 872 | 321 | 6107 | 333 | 0.724 | 0.950 | 0.837 |
| tetracycline | 1550 | 1105 | 1012 | 106 | 339 | 93 | 0.916 | 0.762 | 0.839 |
| chloramphenicol | 1326 | 752 | 639 | 93 | 481 | 113 | 0.850 | 0.838 | 0.844 |
| ciprofloxacin | 7966 | 2410 | 1827 | 388 | 5168 | 583 | 0.758 | 0.930 | 0.844 |
| nalidixic acid | 1769 | 734 | 594 | 104 | 931 | 140 | 0.809 | 0.900 | 0.854 |
| ceftriaxone | 1051 | 499 | 441 | 92 | 460 | 58 | 0.884 | 0.833 | 0.859 |
| trimethoprim/sulfamethoxazole | 4741 | 1900 | 1559 | 257 | 2584 | 341 | 0.821 | 0.910 | 0.865 |
| ampicillin | 7177 | 4270 | 3731 | 349 | 2558 | 539 | 0.874 | 0.880 | 0.877 |
| gentamicin | 7934 | 1219 | 997 | 299 | 6416 | 222 | 0.818 | 0.955 | 0.887 |
| cefotaxime | 7269 | 1751 | 1458 | 272 | 5246 | 293 | 0.833 | 0.951 | 0.892 |

### Table S27 LightGBM sensitivity analysis under an identical protocol

Average precision on the same 22,319-family presence matrices and frozen folds, comparing the published logistic regression (LR) with a second specification that selects the 2,000 strongest chi-square features within each fold and then fits LightGBM (LGB). This is a sensitivity analysis of the workflow ordering under a changed modelling pipeline, not a reproduction of the complete PanKA pipeline, which uses an independent PanTA and Prokka toolchain. Rows are ordered by LGB expanded-workflow average precision. The expanded workflow exceeds the single-reference workflow on all 33 tasks under both specifications. LGB exceeds LR on 31 of the 33 expanded-workflow tasks and on 28 of the 33 single-reference tasks, and the expanded–single gap widens on 21 tasks and narrows on 12. Macro values are LR 0.7906 versus 0.5750 (gap +0.2156) and LGB 0.8572 versus 0.6178 (gap +0.2394).

| Task | n | n_R | LR expanded | LR single-reference | LGB expanded | LGB single-reference |
|---|---|---|---|---|---|---|
| meropenem | 6471 | 100 | 0.231 | 0.058 | 0.449 | 0.114 |
| ceftazidime/clavulanic acid | 539 | 136 | 0.466 | 0.319 | 0.509 | 0.334 |
| piperacillin/tazobactam | 6406 | 504 | 0.484 | 0.163 | 0.633 | 0.177 |
| amoxycillin_clavulanic_acid | 345 | 185 | 0.600 | 0.554 | 0.666 | 0.610 |
| cefotaxime/clavulanic acid | 540 | 295 | 0.614 | 0.511 | 0.704 | 0.489 |
| cefuroxime | 4678 | 712 | 0.632 | 0.320 | 0.766 | 0.463 |
| imipenem | 2307 | 138 | 0.710 | 0.282 | 0.794 | 0.449 |
| cefepime | 1742 | 491 | 0.670 | 0.464 | 0.806 | 0.539 |
| amoxicillin/clavulanic acid | 4406 | 1481 | 0.671 | 0.435 | 0.816 | 0.461 |
| ertapenem | 1098 | 234 | 0.724 | 0.378 | 0.852 | 0.440 |
| tobramycin | 1666 | 383 | 0.760 | 0.393 | 0.868 | 0.450 |
| cefoxitin | 1720 | 486 | 0.786 | 0.472 | 0.876 | 0.543 |
| aztreonam | 1756 | 618 | 0.777 | 0.600 | 0.879 | 0.596 |
| nalidixic acid | 1769 | 734 | 0.896 | 0.726 | 0.881 | 0.773 |
| sulfamethoxazole | 388 | 199 | 0.828 | 0.595 | 0.884 | 0.613 |
| ceftazidime | 7633 | 1205 | 0.769 | 0.386 | 0.890 | 0.430 |
| levofloxacin | 959 | 768 | 0.910 | 0.867 | 0.908 | 0.838 |
| ciprofloxacin | 7966 | 2410 | 0.863 | 0.727 | 0.911 | 0.827 |
| gentamicin | 7934 | 1219 | 0.840 | 0.330 | 0.919 | 0.419 |
| ampicillin/sulbactam | 725 | 507 | 0.874 | 0.777 | 0.921 | 0.785 |
| streptomycin | 973 | 736 | 0.919 | 0.796 | 0.922 | 0.792 |
| trimethoprim/sulfamethoxazole | 4741 | 1900 | 0.889 | 0.618 | 0.933 | 0.626 |
| trimethoprim | 1225 | 540 | 0.856 | 0.538 | 0.939 | 0.563 |
| chloramphenicol | 1326 | 752 | 0.920 | 0.694 | 0.939 | 0.754 |
| doxycycline | 556 | 440 | 0.935 | 0.815 | 0.943 | 0.878 |
| kanamycin | 600 | 477 | 0.913 | 0.846 | 0.943 | 0.842 |
| cefotaxime | 7269 | 1751 | 0.878 | 0.497 | 0.944 | 0.589 |
| cefazolin | 987 | 827 | 0.951 | 0.867 | 0.957 | 0.911 |
| amoxicillin | 1241 | 767 | 0.928 | 0.717 | 0.957 | 0.722 |
| ceftriaxone | 1051 | 499 | 0.918 | 0.744 | 0.966 | 0.807 |
| tetracycline | 1550 | 1105 | 0.952 | 0.812 | 0.967 | 0.854 |
| ampicillin | 7177 | 4270 | 0.957 | 0.780 | 0.970 | 0.800 |
| cephalothin | 441 | 302 | 0.964 | 0.893 | 0.975 | 0.897 |

---

### Table S28 Complete reference-coordinate scaling configurations (S1, frozen grouped CV)

| Configuration | Node fraction | Mean genome coverage | Macro AP |
|---|---|---|---|
| persistent | 0.1468 | 0.6411 | 0.50610 |
| persistent_shell | 0.4193 | 0.9243 | 0.77535 |
| all | 1.0000 | 1.0000 | 0.79056 |
| prev_05 | 0.0500 | 0.2194 | 0.45058 |
| prev_10 | 0.1000 | 0.4384 | 0.49547 |
| prev_20 | 0.2000 | 0.7897 | 0.69477 |
| prev_30 | 0.3000 | 0.8855 | 0.77334 |
| prev_40 | 0.4000 | 0.9195 | 0.77698 |
| prev_50 | 0.5000 | 0.9379 | 0.78202 |
| prev_60 | 0.6000 | 0.9515 | 0.78423 |
| prev_70 | 0.7000 | 0.9613 | 0.78744 |
| prev_80 | 0.8000 | 0.9737 | 0.78680 |
| prev_90 | 0.9000 | 0.9859 | 0.78810 |
| rand_s0_10 | 0.1000 | 0.0984 | 0.74655 |
| rand_s0_25 | 0.2500 | 0.2451 | 0.75191 |
| rand_s0_50 | 0.5000 | 0.5002 | 0.76137 |
| rand_s0_75 | 0.7500 | 0.7501 | 0.77755 |
| rand_s1_10 | 0.1000 | 0.0963 | 0.76714 |
| rand_s1_25 | 0.2500 | 0.2450 | 0.78412 |
| rand_s1_50 | 0.5000 | 0.5006 | 0.79372 |
| rand_s1_75 | 0.7500 | 0.7526 | 0.79041 |
| rand_s2_10 | 0.1000 | 0.1022 | 0.72341 |
| rand_s2_25 | 0.2500 | 0.2510 | 0.76949 |
| rand_s2_50 | 0.5000 | 0.4984 | 0.77296 |
| rand_s2_75 | 0.7500 | 0.7563 | 0.78604 |

### Table S29 Per-task mechanism decomposition and partition signal (S2)

| Antibiotic | Mechanism | Graph AP | Linear AP | ΔAP | Persistent signal | Shell signal | Cloud signal |
|---|---|---|---|---|---|---|---|
| amoxicillin | acquired | 0.9276 | 0.7170 | +0.2105 | 2.13 | 53.64 | 20.38 |
| amoxicillin/clavulanic acid | acquired | 0.6712 | 0.4349 | +0.2363 | 1.15 | 26.11 | 20.88 |
| amoxycillin_clavulanic_acid | acquired | 0.5999 | 0.5536 | +0.0463 | 1.89 | 29.93 | 31.09 |
| ampicillin | acquired | 0.9567 | 0.7803 | +0.1764 | 1.72 | 92.05 | 32.02 |
| ampicillin/sulbactam | acquired | 0.8744 | 0.7765 | +0.0979 | 2.10 | 42.75 | 35.25 |
| aztreonam | acquired | 0.7766 | 0.6003 | +0.1764 | 2.59 | 149.47 | 54.53 |
| cefazolin | acquired | 0.9513 | 0.8668 | +0.0845 | 2.36 | 40.19 | 27.46 |
| cefepime | acquired | 0.6698 | 0.4637 | +0.2061 | 10.24 | 74.67 | 39.50 |
| cefotaxime | acquired | 0.8785 | 0.4973 | +0.3812 | 1.67 | 114.71 | 43.02 |
| cefotaxime/clavulanic acid | acquired | 0.6139 | 0.5111 | +0.1028 | 1.36 | 18.09 | 23.22 |
| cefoxitin | acquired | 0.7859 | 0.4716 | +0.3143 | 1.56 | 45.93 | 44.93 |
| ceftazidime | acquired | 0.7691 | 0.3861 | +0.3830 | 0.93 | 65.65 | 27.04 |
| ceftazidime/clavulanic acid | acquired | 0.4663 | 0.3188 | +0.1475 | 1.80 | 26.47 | 25.57 |
| ceftriaxone | acquired | 0.9181 | 0.7444 | +0.1738 | 20.94 | 226.29 | 85.46 |
| cefuroxime | acquired | 0.6319 | 0.3198 | +0.3121 | 4.93 | 69.94 | 23.01 |
| cephalothin | acquired | 0.9644 | 0.8931 | +0.0713 | 4.47 | 69.72 | 51.26 |
| chloramphenicol | acquired | 0.9203 | 0.6942 | +0.2262 | 33.68 | 119.71 | 69.15 |
| ciprofloxacin | point_mutation | 0.8631 | 0.7270 | +0.1361 | 2.67 | 149.68 | 46.07 |
| doxycycline | acquired | 0.9353 | 0.8154 | +0.1199 | 2.62 | 58.74 | 31.60 |
| ertapenem | acquired | 0.7242 | 0.3779 | +0.3463 | 3.29 | 50.04 | 49.46 |
| gentamicin | acquired | 0.8402 | 0.3305 | +0.5097 | 0.98 | 71.65 | 30.65 |
| imipenem | acquired | 0.7095 | 0.2816 | +0.4279 | 2.30 | 48.25 | 28.74 |
| kanamycin | acquired | 0.9134 | 0.8458 | +0.0677 | 1.67 | 33.95 | 26.89 |
| levofloxacin | point_mutation | 0.9102 | 0.8666 | +0.0436 | 6.18 | 52.31 | 31.81 |
| meropenem | acquired | 0.2314 | 0.0577 | +0.1737 | 0.50 | 10.22 | 11.50 |
| nalidixic acid | point_mutation | 0.8959 | 0.7259 | +0.1700 | 3.94 | 244.06 | 79.98 |
| piperacillin/tazobactam | acquired | 0.4841 | 0.1631 | +0.3210 | 0.85 | 15.93 | 24.47 |
| streptomycin | acquired | 0.9190 | 0.7963 | +0.1227 | 9.31 | 62.15 | 41.15 |
| sulfamethoxazole | acquired | 0.8281 | 0.5948 | +0.2333 | 10.43 | 90.71 | 79.06 |
| tetracycline | acquired | 0.9525 | 0.8123 | +0.1401 | 8.83 | 86.80 | 54.93 |
| tobramycin | acquired | 0.7596 | 0.3930 | +0.3666 | 7.46 | 59.90 | 30.14 |
| trimethoprim | acquired | 0.8564 | 0.5383 | +0.3181 | 5.86 | 61.11 | 36.89 |
| trimethoprim/sulfamethoxazole | acquired | 0.8894 | 0.6179 | +0.2716 | 5.50 | 135.22 | 38.99 |

Baseline compensation: slope -0.3530, intercept 0.4185, R² 0.4280.  
Mechanism group: mutation mean 0.1166, acquired mean 0.2255, difference 0.1089, permutation p = 0.133.  
Partition signal share: persistent 0.0424, shell 0.6303, cloud 0.3273.

### Table S30 Earlier cohort-wide masking analysis in K. pneumoniae (S3, 355 isolates, ten drugs)

> **Superseded for strict induction by P0-12/Table S54.** The "independent" columns below used prediction-time masking after a shared cohort-wide family clustering and therefore were not fold-specific PPanGGOLiN rebuilds. They are retained as the historical leakage/mask audit.

| Antibiotic | n | n_R | Masked full AP | Masked persistent AP | Unmasked full AP | Unmasked persistent AP |
|---|---|---|---|---|---|---|
| ciprofloxacin | 255 | 171 | 0.9515 | 0.8400 | 0.9515 | 0.8399 |
| gentamicin | 236 | 86 | 0.6662 | 0.4243 | 0.6660 | 0.4239 |
| meropenem | 242 | 66 | 0.7543 | 0.4015 | 0.7543 | 0.4028 |
| cefepime | 245 | 139 | 0.8992 | 0.6237 | 0.8995 | 0.6236 |
| ceftazidime | 124 | 98 | 0.9791 | 0.8053 | 0.9791 | 0.8048 |
| amikacin | 256 | 52 | 0.7895 | 0.5086 | 0.7895 | 0.5095 |
| trimethoprim/sulfamethoxazole | 221 | 140 | 0.9380 | 0.7052 | 0.9380 | 0.7047 |
| ertapenem | 199 | 75 | 0.7665 | 0.5351 | 0.7667 | 0.5346 |
| piperacillin/tazobactam | 227 | 124 | 0.8738 | 0.6690 | 0.8738 | 0.6702 |
| levofloxacin | 205 | 117 | 0.8883 | 0.8675 | 0.8883 | 0.8677 |

### Table S31 Applicability-domain classification of all 33 tasks (S4)

| Antibiotic | Domain | Mechanism | Internal ΔAP | Linear AP | n | n_R |
|---|---|---|---|---|---|---|
| amoxicillin | moderate | acquired | +0.2105 | 0.7170 | 1241 | 767 |
| amoxicillin/clavulanic acid | robust | acquired | +0.2363 | 0.4349 | 4406 | 1481 |
| amoxycillin_clavulanic_acid | moderate | acquired | +0.0463 | 0.5536 | 345 | 185 |
| ampicillin | robust | acquired | +0.1764 | 0.7803 | 7177 | 4270 |
| ampicillin/sulbactam | moderate | acquired | +0.0979 | 0.7765 | 725 | 507 |
| aztreonam | moderate | acquired | +0.1764 | 0.6003 | 1756 | 618 |
| cefazolin | moderate | acquired | +0.0845 | 0.8668 | 987 | 827 |
| cefepime | moderate | acquired | +0.2061 | 0.4637 | 1742 | 491 |
| cefotaxime | moderate | acquired | +0.3812 | 0.4973 | 7269 | 1751 |
| cefotaxime/clavulanic acid | moderate | acquired | +0.1028 | 0.5111 | 540 | 295 |
| cefoxitin | robust | acquired | +0.3143 | 0.4716 | 1720 | 486 |
| ceftazidime | moderate | acquired | +0.3830 | 0.3861 | 7633 | 1205 |
| ceftazidime/clavulanic acid | moderate | acquired | +0.1475 | 0.3188 | 539 | 136 |
| ceftriaxone | moderate | acquired | +0.1738 | 0.7444 | 1051 | 499 |
| cefuroxime | moderate | acquired | +0.3121 | 0.3198 | 4678 | 712 |
| cephalothin | moderate | acquired | +0.0713 | 0.8931 | 441 | 302 |
| chloramphenicol | moderate | acquired | +0.2262 | 0.6942 | 1326 | 752 |
| ciprofloxacin | boundary | point_mutation | +0.1361 | 0.7270 | 7966 | 2410 |
| doxycycline | moderate | acquired | +0.1199 | 0.8154 | 556 | 440 |
| ertapenem | robust | acquired | +0.3463 | 0.3779 | 1098 | 234 |
| gentamicin | robust | acquired | +0.5097 | 0.3305 | 7934 | 1219 |
| imipenem | moderate | acquired | +0.4279 | 0.2816 | 2307 | 138 |
| kanamycin | moderate | acquired | +0.0677 | 0.8458 | 600 | 477 |
| levofloxacin | moderate | point_mutation | +0.0436 | 0.8666 | 959 | 768 |
| meropenem | robust | acquired | +0.1737 | 0.0577 | 6471 | 100 |
| nalidixic acid | moderate | point_mutation | +0.1700 | 0.7259 | 1769 | 734 |
| piperacillin/tazobactam | robust | acquired | +0.3210 | 0.1631 | 6406 | 504 |
| streptomycin | moderate | acquired | +0.1227 | 0.7963 | 973 | 736 |
| sulfamethoxazole | moderate | acquired | +0.2333 | 0.5948 | 388 | 199 |
| tetracycline | moderate | acquired | +0.1401 | 0.8123 | 1550 | 1105 |
| tobramycin | moderate | acquired | +0.3666 | 0.3930 | 1666 | 383 |
| trimethoprim | moderate | acquired | +0.3181 | 0.5383 | 1225 | 540 |
| trimethoprim/sulfamethoxazole | moderate | acquired | +0.2716 | 0.6179 | 4741 | 1900 |

Domain counts: robust 7, moderate 25, boundary 1.  
Gain predictor leave-one-task-out cross-validated \(R^2\) was 0.3758 (correlation 0.6248). This LOOCV statistic is distinct from the in-sample full-model \(R^2=0.360\) quoted in the main text.  
Standardised coefficients: linear_ap -0.0806, shell_signal 0.0413, cloud_signal -0.0038, is_quinolone -0.0243.

### Table S32 Principled reference selection under a genome budget (S5)

| Configuration | Node fraction | Macro AP | % of full |
|---|---|---|---|
| greedy_k5 | 0.3727 | 0.74005 | 0.9361 |
| greedy_k10 | 0.4749 | 0.77559 | 0.9811 |
| greedy_k20 | 0.5982 | 0.77723 | 0.9831 |
| greedy_k40 | 0.7304 | 0.78914 | 0.9982 |
| greedy_k80 | 0.8617 | 0.78906 | 0.9981 |
| greedy_k150 | 0.9662 | 0.78911 | 0.9982 |
| greedy_k250 | 0.9998 | 0.79047 | 0.9999 |
| greedy_k308 | 1.0000 | 0.79056 | 1.0000 |

The random control is twenty independently sampled genome subsets at each of the three budgets \(k=10, 40, 150\) (60 subsets in total). Summary statistics on macro AP:

| Budget | Random mean | Random SD | 2.5–97.5 range | Greedy AP | Greedy − random | Greedy percentile |
|---|---|---|---|---|---|---|
| k10 | 0.77018 | 0.00878 | 0.75443–0.78131 | 0.77559 | +0.00540 | 70% |
| k40 | 0.78018 | 0.00443 | 0.77356–0.78649 | 0.78914 | +0.00896 | 100% |
| k150 | 0.78901 | 0.00230 | 0.78460–0.79205 | 0.78911 | +0.00009 | 50% |

The greedy percentile is the fraction of the twenty random subsets scoring below the greedy macro AP. The advantage is small and uncertain at the smallest budget, largest and consistent at the intermediate budget, and absent at the largest budget. The complete 60 subset macro AP values are listed in Table S35.

Greedy genomes needed to cover node fractions: 50% k=12, 90% k=99, 95% k=135, 99% k=191, 100% k=254.

### Table S33 Strict per-fold inductive per-drug performance in S. aureus (S6b; the reference is rebuilt from the 320 training isolates within each fold)

| Antibiotic | n | n_R | Persistent AP | Persistent+shell AP | All AP |
|---|---|---|---|---|---|
| penicillin | 316 | 230 | 0.8517 | 0.9859 | 0.9808 |
| methicillin | 321 | 182 | 0.5808 | 0.9941 | 0.9927 |
| ciprofloxacin | 335 | 102 | 0.3672 | 0.6711 | 0.7370 |
| erythromycin | 318 | 133 | 0.4612 | 0.8096 | 0.8210 |
| clindamycin | 311 | 87 | 0.2907 | 0.7529 | 0.7630 |
| gentamicin | 330 | 57 | 0.2723 | 0.6017 | 0.6323 |
| tetracycline | 342 | 54 | 0.2709 | 0.8231 | 0.8061 |
| trimethoprim/sulfamethoxazole | 313 | 24 | 0.1959 | 0.6941 | 0.6093 |

Macro AP: persistent 0.4113, persistent+shell 0.7916, all 0.7928; 400 isolates, 111 lineage groups. No clear all-versus-persistent+shell difference was detected: the paired-bootstrap 95% CI [−0.0124, +0.0119] crosses zero and fold-level differences change sign (range −0.0394 to +0.0188); this interval does not establish exact equivalence.

### Table S34 Bootstrap uncertainty for key S1 coordinate sets

Macro average precision with paired isolate-level bootstrap 95% intervals (1,000 aligned draws).

| Coordinate set | Nodes | Macro AP | Macro 95% CI |
|---|---|---|---|
| Persistent only | 3277 | 0.50610 | 0.50174–0.51529 |
| Persistent + shell | 9359 | 0.77535 | 0.76876–0.78363 |
| All partitions | 22319 | 0.79056 | 0.78412–0.79902 |
| Prevalence top 30% | 6696 | 0.77334 | 0.76654–0.78122 |
| Prevalence top 40% | 8928 | 0.77698 | 0.77067–0.78547 |
| Random 10% of nodes | 2232 | 0.74655 | 0.74039–0.75502 |

Per-task average precision and bootstrap 95% intervals for all 33 phenotypes and six coordinate sets.

| Coordinate set | Phenotype | AP | 95% CI |
|---|---|---|---|
| Persistent only | amoxicillin | 0.65443 | 0.61760–0.69161 |
| Persistent only | amoxicillin/clavulanic acid | 0.38435 | 0.36297–0.40786 |
| Persistent only | amoxycillin_clavulanic_acid | 0.49391 | 0.43345–0.57359 |
| Persistent only | ampicillin | 0.67637 | 0.66153–0.69327 |
| Persistent only | ampicillin/sulbactam | 0.74874 | 0.70764–0.79612 |
| Persistent only | aztreonam | 0.47601 | 0.43928–0.51727 |
| Persistent only | cefazolin | 0.84937 | 0.82069–0.88201 |
| Persistent only | cefepime | 0.36897 | 0.33304–0.40901 |
| Persistent only | cefotaxime | 0.40397 | 0.37995–0.42883 |
| Persistent only | cefotaxime/clavulanic acid | 0.53848 | 0.48445–0.60188 |
| Persistent only | cefoxitin | 0.44563 | 0.40409–0.49627 |
| Persistent only | ceftazidime | 0.27006 | 0.25267–0.29292 |
| Persistent only | ceftazidime/clavulanic acid | 0.27163 | 0.22541–0.33656 |
| Persistent only | ceftriaxone | 0.68016 | 0.63492–0.72837 |
| Persistent only | cefuroxime | 0.22416 | 0.20460–0.24795 |
| Persistent only | cephalothin | 0.82050 | 0.76987–0.86901 |
| Persistent only | chloramphenicol | 0.59874 | 0.56363–0.63759 |
| Persistent only | ciprofloxacin | 0.47569 | 0.45693–0.49609 |
| Persistent only | doxycycline | 0.79646 | 0.75367–0.84468 |
| Persistent only | ertapenem | 0.29633 | 0.24689–0.35315 |
| Persistent only | gentamicin | 0.25274 | 0.23399–0.27420 |
| Persistent only | imipenem | 0.10794 | 0.08571–0.14320 |
| Persistent only | kanamycin | 0.77965 | 0.73611–0.82898 |
| Persistent only | levofloxacin | 0.83310 | 0.80276–0.86617 |
| Persistent only | meropenem | 0.03069 | 0.02227–0.05663 |
| Persistent only | nalidixic acid | 0.62046 | 0.58398–0.65947 |
| Persistent only | piperacillin/tazobactam | 0.12766 | 0.10828–0.15278 |
| Persistent only | streptomycin | 0.75324 | 0.71686–0.79047 |
| Persistent only | sulfamethoxazole | 0.60725 | 0.54028–0.68487 |
| Persistent only | tetracycline | 0.76530 | 0.73566–0.79733 |
| Persistent only | tobramycin | 0.32491 | 0.29301–0.36600 |
| Persistent only | trimethoprim | 0.49275 | 0.45299–0.54089 |
| Persistent only | trimethoprim/sulfamethoxazole | 0.53161 | 0.51075–0.55599 |
| Persistent + shell | amoxicillin | 0.93404 | 0.91627–0.94883 |
| Persistent + shell | amoxicillin/clavulanic acid | 0.68621 | 0.66275–0.71124 |
| Persistent + shell | amoxycillin_clavulanic_acid | 0.59792 | 0.52679–0.67820 |
| Persistent + shell | ampicillin | 0.94518 | 0.93958–0.95066 |
| Persistent + shell | ampicillin/sulbactam | 0.85951 | 0.82618–0.89317 |
| Persistent + shell | aztreonam | 0.77342 | 0.73935–0.80961 |
| Persistent + shell | cefazolin | 0.94509 | 0.92629–0.96308 |
| Persistent + shell | cefepime | 0.63983 | 0.59529–0.68641 |
| Persistent + shell | cefotaxime | 0.86764 | 0.85192–0.88322 |
| Persistent + shell | cefotaxime/clavulanic acid | 0.59511 | 0.53845–0.65976 |
| Persistent + shell | cefoxitin | 0.75878 | 0.72083–0.79086 |
| Persistent + shell | ceftazidime | 0.73706 | 0.70928–0.76190 |
| Persistent + shell | ceftazidime/clavulanic acid | 0.42764 | 0.35088–0.51092 |
| Persistent + shell | ceftriaxone | 0.91340 | 0.89037–0.93515 |
| Persistent + shell | cefuroxime | 0.62868 | 0.59583–0.66636 |
| Persistent + shell | cephalothin | 0.96606 | 0.95178–0.97737 |
| Persistent + shell | chloramphenicol | 0.91719 | 0.89493–0.93651 |
| Persistent + shell | ciprofloxacin | 0.83132 | 0.81567–0.84646 |
| Persistent + shell | doxycycline | 0.93802 | 0.91396–0.95959 |
| Persistent + shell | ertapenem | 0.61542 | 0.54890–0.67746 |
| Persistent + shell | gentamicin | 0.82806 | 0.80504–0.85021 |
| Persistent + shell | imipenem | 0.68741 | 0.61179–0.75940 |
| Persistent + shell | kanamycin | 0.90763 | 0.87630–0.93881 |
| Persistent + shell | levofloxacin | 0.90520 | 0.88299–0.92593 |
| Persistent + shell | meropenem | 0.19526 | 0.12194–0.28466 |
| Persistent + shell | nalidixic acid | 0.87678 | 0.85297–0.89808 |
| Persistent + shell | piperacillin/tazobactam | 0.40857 | 0.36409–0.45277 |
| Persistent + shell | streptomycin | 0.91820 | 0.89765–0.93783 |
| Persistent + shell | sulfamethoxazole | 0.83654 | 0.77889–0.89313 |
| Persistent + shell | tetracycline | 0.94948 | 0.93561–0.96386 |
| Persistent + shell | tobramycin | 0.77254 | 0.73205–0.81526 |
| Persistent + shell | trimethoprim | 0.83805 | 0.80370–0.87054 |
| Persistent + shell | trimethoprim/sulfamethoxazole | 0.88523 | 0.86862–0.90081 |
| All partitions | amoxicillin | 0.92794 | 0.90897–0.94424 |
| All partitions | amoxicillin/clavulanic acid | 0.67121 | 0.64762–0.69579 |
| All partitions | amoxycillin_clavulanic_acid | 0.60037 | 0.52773–0.67933 |
| All partitions | ampicillin | 0.95677 | 0.95195–0.96179 |
| All partitions | ampicillin/sulbactam | 0.87496 | 0.84432–0.90376 |
| All partitions | aztreonam | 0.77822 | 0.74534–0.81500 |
| All partitions | cefazolin | 0.95093 | 0.93389–0.96805 |
| All partitions | cefepime | 0.67030 | 0.62493–0.71971 |
| All partitions | cefotaxime | 0.87923 | 0.86321–0.89422 |
| All partitions | cefotaxime/clavulanic acid | 0.61373 | 0.55510–0.67689 |
| All partitions | cefoxitin | 0.78524 | 0.75260–0.81511 |
| All partitions | ceftazidime | 0.76782 | 0.74391–0.79128 |
| All partitions | ceftazidime/clavulanic acid | 0.46874 | 0.39089–0.55076 |
| All partitions | ceftriaxone | 0.91792 | 0.89457–0.94087 |
| All partitions | cefuroxime | 0.63066 | 0.59432–0.66780 |
| All partitions | cephalothin | 0.96437 | 0.95117–0.97563 |
| All partitions | chloramphenicol | 0.92018 | 0.89810–0.93947 |
| All partitions | ciprofloxacin | 0.86293 | 0.84928–0.87551 |
| All partitions | doxycycline | 0.93528 | 0.91262–0.95614 |
| All partitions | ertapenem | 0.72221 | 0.65797–0.77754 |
| All partitions | gentamicin | 0.84083 | 0.81833–0.86232 |
| All partitions | imipenem | 0.70924 | 0.63053–0.77668 |
| All partitions | kanamycin | 0.91351 | 0.88371–0.94059 |
| All partitions | levofloxacin | 0.90976 | 0.88782–0.93079 |
| All partitions | meropenem | 0.23132 | 0.14666–0.32563 |
| All partitions | nalidixic acid | 0.89562 | 0.87299–0.91613 |
| All partitions | piperacillin/tazobactam | 0.48355 | 0.43507–0.52778 |
| All partitions | streptomycin | 0.91913 | 0.89665–0.93960 |
| All partitions | sulfamethoxazole | 0.82813 | 0.76731–0.88645 |
| All partitions | tetracycline | 0.95245 | 0.93985–0.96590 |
| All partitions | tobramycin | 0.75969 | 0.71813–0.80424 |
| All partitions | trimethoprim | 0.85644 | 0.82308–0.88658 |
| All partitions | trimethoprim/sulfamethoxazole | 0.88976 | 0.87341–0.90498 |
| Prevalence top 30% | amoxicillin | 0.93906 | 0.92388–0.95212 |
| Prevalence top 30% | amoxicillin/clavulanic acid | 0.69228 | 0.66726–0.71531 |
| Prevalence top 30% | amoxycillin_clavulanic_acid | 0.61805 | 0.54655–0.69489 |
| Prevalence top 30% | ampicillin | 0.95026 | 0.94520–0.95528 |
| Prevalence top 30% | ampicillin/sulbactam | 0.86384 | 0.83271–0.89411 |
| Prevalence top 30% | aztreonam | 0.77143 | 0.73610–0.80995 |
| Prevalence top 30% | cefazolin | 0.95233 | 0.93588–0.96727 |
| Prevalence top 30% | cefepime | 0.62785 | 0.58465–0.67469 |
| Prevalence top 30% | cefotaxime | 0.86807 | 0.85076–0.88421 |
| Prevalence top 30% | cefotaxime/clavulanic acid | 0.60066 | 0.54204–0.66319 |
| Prevalence top 30% | cefoxitin | 0.76473 | 0.72966–0.79839 |
| Prevalence top 30% | ceftazidime | 0.73939 | 0.71299–0.76370 |
| Prevalence top 30% | ceftazidime/clavulanic acid | 0.40443 | 0.33264–0.48761 |
| Prevalence top 30% | ceftriaxone | 0.90368 | 0.87849–0.92691 |
| Prevalence top 30% | cefuroxime | 0.64638 | 0.61311–0.68247 |
| Prevalence top 30% | cephalothin | 0.96194 | 0.94672–0.97423 |
| Prevalence top 30% | chloramphenicol | 0.90160 | 0.87680–0.92220 |
| Prevalence top 30% | ciprofloxacin | 0.82908 | 0.81368–0.84465 |
| Prevalence top 30% | doxycycline | 0.93639 | 0.91238–0.95641 |
| Prevalence top 30% | ertapenem | 0.56646 | 0.49810–0.63634 |
| Prevalence top 30% | gentamicin | 0.81315 | 0.79054–0.83482 |
| Prevalence top 30% | imipenem | 0.70382 | 0.62665–0.77124 |
| Prevalence top 30% | kanamycin | 0.91853 | 0.89217–0.94350 |
| Prevalence top 30% | levofloxacin | 0.90471 | 0.87897–0.92759 |
| Prevalence top 30% | meropenem | 0.22877 | 0.14756–0.31680 |
| Prevalence top 30% | nalidixic acid | 0.85888 | 0.83337–0.88217 |
| Prevalence top 30% | piperacillin/tazobactam | 0.36446 | 0.32254–0.41000 |
| Prevalence top 30% | streptomycin | 0.91816 | 0.89675–0.93833 |
| Prevalence top 30% | sulfamethoxazole | 0.84364 | 0.78854–0.89380 |
| Prevalence top 30% | tetracycline | 0.95551 | 0.94228–0.96835 |
| Prevalence top 30% | tobramycin | 0.78675 | 0.74683–0.82663 |
| Prevalence top 30% | trimethoprim | 0.82203 | 0.78848–0.85407 |
| Prevalence top 30% | trimethoprim/sulfamethoxazole | 0.86394 | 0.84683–0.87944 |
| Prevalence top 40% | amoxicillin | 0.93262 | 0.91461–0.94787 |
| Prevalence top 40% | amoxicillin/clavulanic acid | 0.69191 | 0.66883–0.71623 |
| Prevalence top 40% | amoxycillin_clavulanic_acid | 0.60405 | 0.53120–0.68294 |
| Prevalence top 40% | ampicillin | 0.94504 | 0.93959–0.95035 |
| Prevalence top 40% | ampicillin/sulbactam | 0.85913 | 0.82597–0.89349 |
| Prevalence top 40% | aztreonam | 0.77726 | 0.74371–0.81208 |
| Prevalence top 40% | cefazolin | 0.94746 | 0.92894–0.96447 |
| Prevalence top 40% | cefepime | 0.64233 | 0.59869–0.68796 |
| Prevalence top 40% | cefotaxime | 0.86798 | 0.85186–0.88401 |
| Prevalence top 40% | cefotaxime/clavulanic acid | 0.59542 | 0.53947–0.66007 |
| Prevalence top 40% | cefoxitin | 0.76344 | 0.72612–0.79582 |
| Prevalence top 40% | ceftazidime | 0.74134 | 0.71368–0.76589 |
| Prevalence top 40% | ceftazidime/clavulanic acid | 0.42270 | 0.34766–0.50915 |
| Prevalence top 40% | ceftriaxone | 0.91294 | 0.88997–0.93445 |
| Prevalence top 40% | cefuroxime | 0.62998 | 0.59767–0.66841 |
| Prevalence top 40% | cephalothin | 0.96665 | 0.95302–0.97753 |
| Prevalence top 40% | chloramphenicol | 0.91506 | 0.89155–0.93478 |
| Prevalence top 40% | ciprofloxacin | 0.82839 | 0.81317–0.84323 |
| Prevalence top 40% | doxycycline | 0.93530 | 0.91045–0.95692 |
| Prevalence top 40% | ertapenem | 0.62030 | 0.55149–0.68251 |
| Prevalence top 40% | gentamicin | 0.82247 | 0.79858–0.84422 |
| Prevalence top 40% | imipenem | 0.69167 | 0.61734–0.76284 |
| Prevalence top 40% | kanamycin | 0.91058 | 0.88081–0.93855 |
| Prevalence top 40% | levofloxacin | 0.90797 | 0.88605–0.92805 |
| Prevalence top 40% | meropenem | 0.20190 | 0.12682–0.29072 |
| Prevalence top 40% | nalidixic acid | 0.87939 | 0.85584–0.89973 |
| Prevalence top 40% | piperacillin/tazobactam | 0.41746 | 0.37292–0.46271 |
| Prevalence top 40% | streptomycin | 0.92299 | 0.90323–0.94180 |
| Prevalence top 40% | sulfamethoxazole | 0.83883 | 0.78128–0.89519 |
| Prevalence top 40% | tetracycline | 0.95129 | 0.93773–0.96503 |
| Prevalence top 40% | tobramycin | 0.77272 | 0.73348–0.81456 |
| Prevalence top 40% | trimethoprim | 0.83750 | 0.80301–0.87061 |
| Prevalence top 40% | trimethoprim/sulfamethoxazole | 0.88615 | 0.86995–0.90160 |
| Random 10% of nodes | amoxicillin | 0.83031 | 0.80015–0.85983 |
| Random 10% of nodes | amoxicillin/clavulanic acid | 0.65793 | 0.63372–0.68269 |
| Random 10% of nodes | amoxycillin_clavulanic_acid | 0.58898 | 0.51584–0.66697 |
| Random 10% of nodes | ampicillin | 0.89770 | 0.88946–0.90671 |
| Random 10% of nodes | ampicillin/sulbactam | 0.84807 | 0.81045–0.88177 |
| Random 10% of nodes | aztreonam | 0.68591 | 0.64773–0.72600 |
| Random 10% of nodes | cefazolin | 0.92836 | 0.90799–0.94799 |
| Random 10% of nodes | cefepime | 0.51857 | 0.47542–0.56645 |
| Random 10% of nodes | cefotaxime | 0.73080 | 0.70810–0.75164 |
| Random 10% of nodes | cefotaxime/clavulanic acid | 0.59569 | 0.53858–0.66242 |
| Random 10% of nodes | cefoxitin | 0.79250 | 0.75934–0.82233 |
| Random 10% of nodes | ceftazidime | 0.59995 | 0.57065–0.62704 |
| Random 10% of nodes | ceftazidime/clavulanic acid | 0.34260 | 0.27854–0.42492 |
| Random 10% of nodes | ceftriaxone | 0.88446 | 0.85474–0.91434 |
| Random 10% of nodes | cefuroxime | 0.41975 | 0.38458–0.45837 |
| Random 10% of nodes | cephalothin | 0.93771 | 0.91558–0.95553 |
| Random 10% of nodes | chloramphenicol | 0.89222 | 0.86679–0.91404 |
| Random 10% of nodes | ciprofloxacin | 0.82526 | 0.80984–0.84163 |
| Random 10% of nodes | doxycycline | 0.94869 | 0.92669–0.96594 |
| Random 10% of nodes | ertapenem | 0.66392 | 0.60188–0.72336 |
| Random 10% of nodes | gentamicin | 0.83363 | 0.81026–0.85509 |
| Random 10% of nodes | imipenem | 0.71731 | 0.64844–0.78550 |
| Random 10% of nodes | kanamycin | 0.89203 | 0.86056–0.92184 |
| Random 10% of nodes | levofloxacin | 0.90806 | 0.88451–0.92958 |
| Random 10% of nodes | meropenem | 0.21640 | 0.13970–0.32059 |
| Random 10% of nodes | nalidixic acid | 0.87726 | 0.85363–0.90040 |
| Random 10% of nodes | piperacillin/tazobactam | 0.45459 | 0.40747–0.50022 |
| Random 10% of nodes | streptomycin | 0.89567 | 0.86989–0.92033 |
| Random 10% of nodes | sulfamethoxazole | 0.83138 | 0.77002–0.89501 |
| Random 10% of nodes | tetracycline | 0.94607 | 0.93150–0.96048 |
| Random 10% of nodes | tobramycin | 0.75848 | 0.71569–0.79896 |
| Random 10% of nodes | trimethoprim | 0.84281 | 0.80969–0.87214 |
| Random 10% of nodes | trimethoprim/sulfamethoxazole | 0.87320 | 0.85611–0.88952 |
### Table S35 Complete S5 random-subset macro average precision

Macro AP for each of the twenty independent random genome subsets per budget, with the greedy value for reference.

| Budget | Subset | Macro AP |
|---|---|---|
| k10 | 0 | 0.77102 |
| k10 | 1 | 0.76862 |
| k10 | 2 | 0.77655 |
| k10 | 3 | 0.75513 |
| k10 | 4 | 0.77380 |
| k10 | 5 | 0.77976 |
| k10 | 6 | 0.77358 |
| k10 | 7 | 0.77066 |
| k10 | 8 | 0.77470 |
| k10 | 9 | 0.77374 |
| k10 | 10 | 0.76338 |
| k10 | 11 | 0.77905 |
| k10 | 12 | 0.75380 |
| k10 | 13 | 0.77985 |
| k10 | 14 | 0.76962 |
| k10 | 15 | 0.75533 |
| k10 | 16 | 0.76407 |
| k10 | 17 | 0.77768 |
| k10 | 18 | 0.76073 |
| k10 | 19 | 0.78262 |
| k10 | greedy | 0.77559 |
| k40 | 0 | 0.78133 |
| k40 | 1 | 0.77506 |
| k40 | 2 | 0.78307 |
| k40 | 3 | 0.78236 |
| k40 | 4 | 0.78017 |
| k40 | 5 | 0.78074 |
| k40 | 6 | 0.78493 |
| k40 | 7 | 0.78619 |
| k40 | 8 | 0.77563 |
| k40 | 9 | 0.77331 |
| k40 | 10 | 0.78104 |
| k40 | 11 | 0.77576 |
| k40 | 12 | 0.78660 |
| k40 | 13 | 0.78119 |
| k40 | 14 | 0.78161 |
| k40 | 15 | 0.77481 |
| k40 | 16 | 0.77572 |
| k40 | 17 | 0.78392 |
| k40 | 18 | 0.77384 |
| k40 | 19 | 0.78636 |
| k40 | greedy | 0.78914 |
| k150 | 0 | 0.78481 |
| k150 | 1 | 0.79196 |
| k150 | 2 | 0.78801 |
| k150 | 3 | 0.79057 |
| k150 | 4 | 0.79070 |
| k150 | 5 | 0.79151 |
| k150 | 6 | 0.79213 |
| k150 | 7 | 0.78675 |
| k150 | 8 | 0.78695 |
| k150 | 9 | 0.78853 |
| k150 | 10 | 0.79066 |
| k150 | 11 | 0.78903 |
| k150 | 12 | 0.78780 |
| k150 | 13 | 0.79098 |
| k150 | 14 | 0.78789 |
| k150 | 15 | 0.78674 |
| k150 | 16 | 0.78441 |
| k150 | 17 | 0.79080 |
| k150 | 18 | 0.78927 |
| k150 | 19 | 0.79077 |
| k150 | greedy | 0.78911 |

**Rank test on the twenty repeats.** The twenty random subsets support a one-sided empirical rank test of the greedy order, with the +1 continuity correction and Bonferroni correction across the three budgets. At k = 40 the greedy macro AP is 0.7891 against a random mean of 0.7802 (SD 0.0044) and zero of twenty random subsets reach it, giving p = 1/21 = 0.048 (Bonferroni-corrected 0.143). The effect is budget-dependent: at k = 10 the rank p is 0.33 and at k = 150 it is 0.52. These are empirical rank p-values from the fixed repeat count. Full statistics are in `m12_rank_power.json`.

### Table S36 Partition-order robustness: all coalition probes, Shapley allocation and permuted negative control (macro AP across 33 tasks, frozen grouped CV)

Coalition macro AP (P, persistent; S, shell; C, cloud):

| Coalition | Macro AP | Coalition | Macro AP |
|---|---|---|---|
| P | 0.506 | PS | 0.777 |
| S | 0.777 | CP | 0.759 |
| C | 0.761 | CS | 0.794 |
| CPS | 0.794 | | |

Shapley mean marginal contribution and permuted-column negative control:

| Partition | Shapley value | Permuted control AP |
|---|---|---|
| Persistent | 0.024 | 0.432 |
| Shell | 0.177 | 0.435 |
| Cloud | 0.160 | 0.429 |

The negative control independently permutes each partition's columns while preserving marginal frequency, breaking cross-partition association; every combination then falls to about 0.43.

### Table S37 Information-ranking comparison: macro AP by ranking rule and feature budget (33 tasks, frozen grouped CV)

| Ranking rule | 50 | 100 | 200 | 500 | 1,000 |
|---|---|---|---|---|---|
| High prevalence | 0.428 | 0.428 | 0.429 | 0.431 | 0.433 |
| Low prevalence | 0.433 | 0.433 | 0.433 | 0.435 | 0.429 |
| Random seed 1 | 0.588 | 0.620 | 0.654 | 0.677 | 0.711 |
| Random seed 2 | 0.576 | 0.591 | 0.656 | 0.679 | 0.740 |
| Random seed 3 | 0.492 | 0.565 | 0.656 | 0.663 | 0.744 |
| Univariate association | 0.824 | 0.839 | 0.837 | 0.827 | 0.820 |
| Known AMR annotation | 0.838 | 0.855 | 0.851 | 0.834 | 0.824 |

Univariate and known-AMR rules reach 0.82–0.85 at the smallest budgets; prevalence-only rules remain near 0.43. **R10 provenance note:** this table preserves the earlier frozen-panel ranking grid. Its ranking code and output do not establish that every supervised or curated ranking was recomputed inside each outer training fold; the reproducible fold-local ANOVA selection result is Table S49. The CARD membership prior is label-independent, whereas univariate association uses phenotype labels. Table S37 should therefore be read as a descriptive historical ranking comparison, not as nested-CV-selected deployment performance.

### Table S38 Exact integer-programme audit of the greedy coverage gap (308 genomes, 22,319 nodes)

| Budget \(k\) | Greedy coverage | LP bound | Greedy / LP | ILP optimum | Greedy / ILP |
|---|---|---|---|---|---|
| 5 | 8,319 | 8,486 | 0.980 | 8,339 | 0.998 |
| 10 | 10,600 | 10,764 | 0.985 | — | — |
| 20 | 13,351 | 13,481 | 0.990 | — | — |
| 40 | 16,301 | 16,352 | 0.997 | — | — |
| 80 | 19,232 | 19,248 | 0.999 | — | — |
| 150 | 21,565 | 21,576 | 0.999 | — | — |

The exact ILP was solved at \(k=5\) (HiGHS, optimal); remaining budgets report the LP relaxation. For those rows, greedy/LP is a conservative lower bound on greedy/true-OPT because LP is an upper bound on the integer optimum. The \(1-1/e\) result is a worst-case approximation guarantee for the coverage objective; the observed near-unity empirical ratios are not an additional empirical test of that theorem.

### Table S39 External threshold recalibration, prior-shift and calibration (eight drugs; AP is stepwise average precision)

| Drug | \(n\) | Fixed 0.5 sens/spec | 90%-spec threshold (sens) | Prior-shift sens |
|---|---|---|---|---|
| Amoxicillin/clavulanate | 724 | 0.676 / 0.717 | 0.984 (0.436) | 0.707 |
| Ampicillin | 719 | 0.875 / 0.786 | 0.987 (0.681) | 0.940 |
| Cefoxitin | 718 | 0.376 / 0.880 | 0.720 (0.325) | 0.282 |
| Ciprofloxacin | 721 | 0.847 / 0.899 | 0.649 (0.844) | 0.844 |
| Ertapenem | 697 | 0.755 / 0.976 | 0.064 (0.871) | 0.663 |
| Gentamicin | 731 | 0.830 / 0.947 | 0.073 (0.907) | 0.808 |
| Meropenem | 667 | 0.083 / 0.984 | 0.004 (0.283) | 0.067 |
| Piperacillin/tazobactam | 634 | 0.712 / 0.932 | 0.403 (0.723) | 0.686 |

Measured disk/MIC discordance mapped onto the random-label-flip curve, and meropenem calibration:

| Quantity | Value |
|---|---|
| AMC discordance 0.277 → interpolated AP (drop) | 0.433 (−0.283) |
| MEM discordance 0.159 → interpolated AP (drop) | 0.515 (−0.201) |
| Meropenem AP: raw / Platt / isotonic | 0.169 / 0.140 / 0.092 |

The random-flip curve is a lower-fidelity reference because measured discordance is structured rather than uniformly random.

### Table S40 K. pneumoniae mask audit on ciprofloxacin (33,687 nodes, seed 20261218)

| Fold | Test isolates | Private nodes | Node fraction | Private-read fraction |
|---|---|---|---|---|
| 0 | 50 | 739 | 0.022 | 0.0035 |
| 1 | 46 | 949 | 0.028 | 0.0058 |
| 2 | 58 | 1,360 | 0.040 | 0.0027 |
| 3 | 44 | 1,718 | 0.051 | 0.0109 |
| 4 | 57 | 9,387 | 0.279 | 0.0335 |

Mean private nodes 2,830.6; mean private-read fraction 0.0113; distinct private nodes across folds 14,153. Matrix-level checks all pass (private columns 1 before, 0 after; other columns unchanged). Learnable signal injection gave AP 0.9992 unmasked versus 0.9977 masked; because AP remained high, this is a prediction-time masking-implementation sanity check for column zeroing, not evidence that the injected predictive signal was eliminated or that test genomes did not influence cohort-wide family construction.

### Table S41 Lineage-leakage audit: nearest-neighbour distance and lineage-controlled baselines

Construction-to-cohort nearest-neighbour presence-Jaccard distance (308 construction genomes versus 9,412 isolates), recomputed with float64 intersection accumulation in R10:

| Mean | Median | Min | Max | p05 | p95 | All-pair median | Within 0.05 / 0.10 |
|---|---|---|---|---|---|---|---|
| 0.177 | 0.172 | 0.104 | 0.306 | 0.122 | 0.242 | 0.347 | 0 / 0 |

The historical table reported mean/median/minimum distances of 0.957/0.957/0.948 because uint8 sparse multiplication wrapped intersection counts above 255; those values are superseded. The corrected maximum pairwise intersection was 4,781 retained nodes. The 0.10 threshold is a descriptive gene-content cutoff, not proof that no close isolate, clone or shared outbreak lineage is present. BioSample matching independently covered 4,261 evaluation isolates and left 5,151 without an identity match through that route.

Macro AP under the same frozen folds:

| Input | Macro AP |
|---|---|
| Sequence-type one-hot | 0.448 |
| Core-genome PCA | 0.468 |
| Shell presence only | 0.775 |
| ST + shell | 0.775 |
| All nodes | 0.791 |
| Shell increment after ST | 0.327 |

R10 distance source: `r10_primary_canonical/r10_s41_wide_integer_distance.json`, generated by `r10_recompute_s41_distance.py`.

### Table S42 P0-1 susceptibility-label audit and resampling intervals

The audit begins from 266,659 BV-BRC AST records and records exclusions sequentially. Canonical drug resolution was performed on the genome–drug key table; strict and majority rules are alternative duplicate-conflict policies rather than additional biological samples.

| Audit stage / estimator | Value |
|---|---:|
| Raw AST records | 266,659 |
| Missing phenotype removed | 154,075 |
| Intermediate/other phenotype removed | 4,069 |
| Binary phenotype records before ambiguous-drug exclusion | 108,515 |
| Ambiguous drug-binary records excluded | 13 |
| Parseable binary phenotype records | 108,502 |
| Canonical genome–drug input keys | 103,214 |
| Label-consistent duplicate keys | 103,056 |
| Hard R/S conflicts excluded under strict rule | 158 |
| Strict retained keys | 103,056 |
| Majority-vote retained keys | 103,164 |
| Majority ties dropped | 50 |
| Latest-record retained keys | 104 |
| Latest unresolved keys dropped | 54 |
| Frozen modelled endpoint columns | 33 |
| Frozen macro graph−linear AP point difference | +0.215601 |
| Isolate-bootstrap 95% interval | [+0.207185, +0.222058] |
| ST-cluster bootstrap 95% interval | [+0.201963, +0.228526] |
| Endpoint-resampling 95% interval | [+0.172752, +0.260836] |
| Broad drug-class hierarchical 95% interval | [+0.137728, +0.298964] |

The original 33-column prediction matrix retains frozen endpoint spellings, sample definitions and folds for exact reproduction of the legacy scaling, partition, reference-budget, propagation and dimension-control analyses. The R10 primary performance benchmark instead uses the strict canonical table and regenerated folds reported in Table S48; it contains 91,037 endpoint–isolate pairs. In the legacy matrix, `amoxycillin_clavulanic_acid` remains distinct from `amoxicillin/clavulanic acid` even though the synonym map identifies the two labels. The two denominators and fold realizations must not be pooled as if they were the same cross-validation run.

Source files: `p0_1_endpoints/p0_1_label_funnel.json`, `p0_1_cluster_bootstrap.json`, `canonical_endpoint_summary_strict.csv`, `canonical_clean_pairs_strict.csv`, `canonical_conflicts.csv`, `drug_name_mapping.csv` and `related_endpoint_concordance.csv`.

### Table S43 P0-2/P0-3 same-solver and matched-dimensional controls

All values are macro average precision or paired macro-AP differences over the frozen 33 endpoints. Graph and linear sparse matrices contain 22,319 and 4,128 retained presence columns, respectively. Drug intervals resample endpoint columns; hierarchical intervals resample drugs and then ST clusters within drug.

| Contrast | Macro AP / difference | Drug 95% interval | Hierarchical drug-within-ST 95% interval | Direction |
|---|---:|---:|---:|---:|
| Graph | 0.793464 | — | — | — |
| Linear reference | 0.572820 | — | — | — |
| Graph − linear | +0.220644 | [+0.183724, +0.263257] | [+0.176940, +0.262427] | 33/33 positive |
| Graph − training prevalence, k=4,464 | +0.169343 | [+0.128919, +0.213990] | [+0.127639, +0.207939] | — |
| Graph − global prevalence, k=4,464 | +0.194299 | [+0.155968, +0.231265] | [+0.159038, +0.235625] | — |
| Graph − random matched dimension, k=4,128 | +0.004086 | [+0.000200, +0.008083] | [−0.001562, +0.008618] | 19 positive / 14 negative |
| Graph − MG-coordinate matched, k=4,128 | +0.088503 | [+0.061711, +0.118037] | [+0.061670, +0.116288] | 32 positive / 1 negative |

Persistent, shell and cloud partition node counts are 3,277, 6,082 and 12,960. The displayed random- and MG-coordinate-matched contrasts use the reported 20-member probability ensembles and should not be read as single-model means: for random 4,128-column subsets, individual models averaged 0.7481 (SD 0.0153) while the ensemble reached 0.7894; for partition/frequency-matched subsets, the corresponding values were 0.6649 (SD 0.0176) and 0.7050. The random-dimension ensemble result indicates that column count plus probability aggregation explains much of the high-dimensional score, while the MG-coordinate-matched ensemble contrast indicates that alignment to the species-wide coordinate set retains additional empirical signal under this aggregation. Mapping, family construction and feature selection are not identical across all contrasts, so this is not a pure causal estimate of biological completeness.

Source files: `p0_2_3_dimension_prevalence/p0_2_3_macro_paired_bootstrap.json`, `p0_2_3_key_bootstrap.json`, `p0_2_3_macro_summary.csv`, `p0_2_3_paired_drug_deltas.csv` and `p0_2_3_unit_aps.csv`.

### Table S44 P0-4a/P0-4b exact-depth meropenem real-read results (666 isolates)

The complete-case panel contains 120 resistant and 546 susceptible isolates after repair of six corrupted runs. One susceptible run (`SRR34729538`, isolate C28) was excluded because R1 failed repeated integrity checks. Each included isolate was mapped after deterministic sampling to 300,000 read pairs.

| Analysis / representation | Graph AP | Linear AP | Difference | Isolate 95% interval | Balanced-AP difference | Locked sensitivity G/L | PPV G/L |
|---|---:|---:|---:|---:|---:|---:|---:|
| P0-4a frozen presence model | 0.407447 | 0.225734 | +0.181714 | [+0.126347, +0.243994] | +0.185297 | 0.825 / 0.808 | 0.235 / 0.187 |
| P0-4b binary count>0, corrected | 0.407972 | 0.225087 | +0.182885 | [+0.127628, +0.244669] | +0.186428 | 0.850 / 0.808 | 0.227 / 0.187 |
| P0-4b log(1+count) | 0.565324 | 0.226564 | +0.338760 | [+0.263656, +0.409891] | +0.240245 | 0.967 / 0.942 | 0.236 / 0.185 |

At the default 0.5 threshold, graph/linear sensitivity was 0.075/0.058 for P0-4a and corrected binary P0-4b, and 0.208/0.117 for log-count features. Locked thresholds were derived from internal out-of-fold predictions targeting approximately 80% sensitivity and Platt-calibrated before external scoring.

ST-cluster sensitivity analyses:

| Representation | Known-ST isolates/R | Clusters | Difference [95% interval] | Missing-as-singleton difference [95% interval] |
|---|---:|---:|---:|---:|
| P0-4a presence | 632 / 112 | 129 | +0.170425 [+0.099032, +0.262623] | +0.178928 [+0.112757, +0.265752] |
| P0-4b binary | 632 / 112 | 129 | +0.170430 [+0.100048, +0.265463] | +0.181225 [+0.111817, +0.269526] |
| P0-4b log-count | 632 / 112 | 129 | +0.284683 [+0.114438, +0.389463] | +0.297072 [+0.141690, +0.398774] |

The median known-ST cluster size is one; therefore cluster bootstrap is a sensitivity analysis for repeated sequence types rather than evidence from a large clonal outbreak. PPV and precision depend on the artificially R/S-enriched sampling fraction and do not estimate consecutive-patient PPV.

Source directories: `p0_4_external_panel_mem666/`, `p0_4b_read_aware_mem666_binaryfix/` and `p0_4_external_panel_mem666/st_cluster_bootstrap/`. The pre-fix `p0_4b_read_aware_mem666/` directory is retained for audit but its binary column is invalid because `uint8` conversion wrapped assigned counts above 255.

### Table S45 P0-4c count-level depth and background perturbations

Each row averages 20 binomial-thinning replicates. `Background reads` are added assigned read units from a single real single-end stool run. Fixed-total scenarios replace target units while keeping 600,000 total target-plus-background units. Intervals are paired R/S within-class isolate bootstrap intervals.

| Scenario | Target pairs | Background reads | Encoding | Graph AP | Linear AP | Δ AP [95% CI] |
|---|---:|---:|---|---:|---:|---:|
| Target only | 15,000 | 0 | binary | 0.537679 | 0.260344 | +0.277334 [+0.198533, +0.350011] |
| Fixed total | 15,000 | 570,000 | binary | 0.522765 | 0.259201 | +0.263564 [+0.193086, +0.331637] |
| Target only | 30,000 | 0 | binary | 0.496873 | 0.239863 | +0.257011 [+0.186678, +0.331420] |
| Fixed total | 30,000 | 540,000 | binary | 0.487446 | 0.269581 | +0.217865 [+0.148782, +0.292138] |
| Target only | 75,000 | 0 | binary | 0.452551 | 0.228491 | +0.224060 [+0.162401, +0.291712] |
| Fixed total | 75,000 | 450,000 | binary | 0.440072 | 0.243139 | +0.196933 [+0.137259, +0.259955] |
| Target only | 150,000 | 0 | binary | 0.428181 | 0.229438 | +0.198743 [+0.138431, +0.263819] |
| Fixed total | 150,000 | 300,000 | binary | 0.413290 | 0.238850 | +0.174440 [+0.116794, +0.236337] |
| Target only | 300,000 | 0 | binary | 0.407972 | 0.225087 | +0.182885 [+0.126996, +0.245456] |
| Target only | 15,000 | 0 | log-count | 0.618955 | 0.231162 | +0.387794 [+0.307539, +0.458674] |
| Fixed total | 15,000 | 570,000 | log-count | 0.609533 | 0.228912 | +0.380620 [+0.294632, +0.451648] |
| Target only | 30,000 | 0 | log-count | 0.606024 | 0.239055 | +0.366969 [+0.283172, +0.432388] |
| Fixed total | 30,000 | 540,000 | log-count | 0.605439 | 0.229189 | +0.376250 [+0.298540, +0.445104] |
| Target only | 75,000 | 0 | log-count | 0.597157 | 0.242543 | +0.354614 [+0.276820, +0.423946] |
| Fixed total | 75,000 | 450,000 | log-count | 0.589525 | 0.231235 | +0.358289 [+0.276660, +0.429347] |
| Target only | 150,000 | 0 | log-count | 0.580410 | 0.231903 | +0.348507 [+0.267460, +0.421694] |
| Fixed total | 150,000 | 300,000 | log-count | 0.577151 | 0.233743 | +0.343408 [+0.264352, +0.413424] |
| Target only | 300,000 | 0 | log-count | 0.565324 | 0.226564 | +0.338760 [+0.260016, +0.401877] |

The most conservative known-ST cluster intervals remained positive in all scenarios. At 300,000 target pairs they were +0.171815 [+0.100782, +0.266009] for binary and +0.286496 [+0.117416, +0.392713] for log-count features. Paired mixture-minus-target graph binary effects were small and negative at 75,000 and 150,000 target pairs; isolated linear contrasts were positive but had no monotone dose response and were not multiplicity-adjusted. Absolute low-depth AP is affected by train/deployment count-scale shift and should not be interpreted as a benefit of lower sequencing depth.

Source files: `p0_4c_depth_background_mem666_binaryfix/p0_4c_metrics_long.csv`, `p0_4c_background_effect_paired.csv`, `st_cluster_bootstrap/p0_4c_st_cluster_bootstrap.csv`, `p0_4c_summary.json` and `p0_4c_details.json`.

### Table S46 P0-5 true reduced-reference rebuilding

Oracle greedy coverage sets were rebuilt from family construction through mapping indexes. Evaluation used 300,000 deterministic read pairs per isolate. Intervals compare each budget with `k=308` by paired drug-endpoint resampling.

| Selected genomes | Family nodes | P/S/C node counts | Macro AP | Difference vs k=308 [95% CI] | Direction |
|---:|---:|---:|---:|---:|---:|
| 10 | 10,661 | 3,814 / 273 / 6,574 | 0.769935 | −0.020834 [−0.036090, −0.008233] | 11 positive / 22 negative |
| 40 | 16,351 | 3,676 / 1,372 / 11,303 | 0.786460 | −0.004309 [−0.008580, −0.000057] | 12 positive / 21 negative |
| 150 | 21,567 | 3,485 / 3,990 / 14,092 | 0.786117 | −0.004652 [−0.007794, −0.001558] | 11 positive / 22 negative |
| 308 | 22,319 | 3,277 / 6,082 / 12,960 | 0.790770 | reference | reference |

The `k=308` comparator reused the legacy simulated-read batch, whereas reduced references used deterministic per-isolate reseeding; these intervals therefore include a simulation-batch difference. They are drug-resampling intervals, not strain or ST-cluster intervals.

Source files: `p0_5_budget_rebuild/p0_5_summary.json`, `p0_5_paired_task_metrics.csv`, `p0_5_task_metrics_long.csv`, `p0_5_task_metrics_k*.csv`, `reference_k*.json`, `anchors/k*/family_to_node.json` and `evidence/k*/*.npz`.

### Table S47 P0-6 independent reference-construction resampling at k=40

Five uniform without-replacement genome subsets were independently rebuilt. Across-reference variability is a construction SD/range; drug-bootstrap intervals are endpoint resampling after averaging the five random references within each drug.

| Quantity | Persistent | Persistent + shell | All partitions | Shell share |
|---|---:|---:|---:|---:|
| Random-reference mean macro AP | 0.529602 | 0.692963 | 0.781446 | 0.648659 |
| Across-reference SD | 0.012152 | 0.011265 | 0.004277 | 0.064 pp-scale SD |
| Greedy k=40 macro AP | 0.528427 | 0.708559 | 0.786550 | 0.697854 |
| Random − greedy mean difference | +0.001175 | −0.015596 | −0.005104 | — |
| Difference 95% drug interval | [−0.004077, +0.006651] | [−0.024635, −0.006842] | [−0.011779, +0.000352] | — |

Random-reference ordered shell gain was +0.163360 [+0.133391, +0.194324], cloud gain +0.088483 [+0.059698, +0.121772], total gain +0.251843 [+0.205362, +0.300487], and shell share interval [0.565590, 0.732127]. The legacy greedy `k=308` shell share was 0.947176; it is not from the same deterministic read batch as the new `k=40` replicates.

Source files: `p0_6_reference_resampling/p0_6_summary.json`, `p0_6_paired_drug_bootstrap.json`, `p0_6_paired_drug_bootstrap.csv`, `p0_6_task_metrics_long.csv`, `p0_6_drug_cumulative_wide.csv`, `p0_6_design.json`, `replicates/reference_r0*.json`, `anchors/r0*/family_to_node.json` and `predictions/<rid>/*.npz`.

### Table S48 P0-7/R10 primary strict canonical-label benchmark

The 33 canonical endpoints were rebuilt from `canonical_clean_pairs_strict.csv` and assigned regenerated lineage-grouped folds (seed 20261218). The CUDA model used the balanced L2 logistic objective. R10 designates this table, its pooled out-of-fold predictions and the derived Fig. 2/Table 1 metrics as the primary performance benchmark. The original frozen 33-column matrix and folds remain a separate legacy protocol for the mechanistic controls in Tables S1–S47.

| Quantity | Value |
|---|---:|
| Isolates | 9,412 |
| Endpoint–isolate pairs | 91,037 |
| Canonical endpoints | 33 |
| Macro graph AP | 0.799022 |
| Macro linear AP | 0.577296 |
| Macro graph−linear AP | +0.221726 |
| Endpoint-bootstrap 95% interval from P0-7 aggregation | [+0.182708, +0.263528] |
| Independent 10,000-draw endpoint-bootstrap audit | [+0.183082, +0.261392] |
| Macro graph/linear AUROC | 0.850438 / 0.686534 |
| Macro graph/linear F1 at 0.5 | 0.747634 / 0.570955 |
| Positive endpoints | 33/33 |
| Per-endpoint within-class and lineage intervals | `p0_7_gpu_metrics.csv` |

F1 and balanced accuracy use pooled out-of-fold scores at the fixed 0.5 threshold and are not prevalence-calibrated clinical operating points. Beta-lactam/inhibitor combinations and trimethoprim/sulfamethoxazole remain distinct combination endpoints. Mechanistically related drugs are not deduplicated into one label; coarse mechanism-class resampling is handled separately and has only eight broad units.

Source files: `p0_7_canonical_retrain/p0_7_gpu_summary.json`, `p0_7_canonical_retrain/p0_7_gpu_metrics.csv`, `p0_7_canonical_retrain/p0_7_gpu_details.json`, `predictions_gpu/*.npz`, and the R10 display audit `r10_primary_canonical/r10_canonical_primary_metrics.csv`.

### Table S49 P0-8 fold-local supervised node-selection curve

ANOVA \(F\)-score selection was repeated inside each outer training fold. The comparator is the P0-2/P0-3 CUDA all-node graph fit (`gpu_graph_full`) with the same outer folds and objective. Intervals resample paired endpoint differences. The fixed \(k\) grid is a sensitivity curve; \(k=100\) was not selected by nested validation and its peak should not be reported as a tuned deployment result.

| Selected nodes \(k\) | Macro selected AP | Difference vs all-node AP 0.793459 | Endpoint 95% interval | Positive endpoints |
|---:|---:|---:|---:|---:|
| 50 | 0.823599 | +0.030140 | [+0.007759, +0.052817] | 24/33 |
| 100 | 0.838806 | +0.045347 | [+0.028729, +0.062712] | 27/33 |
| 500 | 0.827349 | +0.033889 | [+0.019297, +0.049299] | 25/33 |
| 1,000 | 0.818837 | +0.025378 | [+0.014830, +0.035973] | 27/33 |
| 2,000 | 0.805380 | +0.011921 | [+0.004197, +0.019781] | 22/33 |
| 4,128 | 0.801772 | +0.008313 | [+0.002680, +0.014097] | 24/33 |

These predictions are leakage-free with respect to outer-test labels, but endpoint-level inspection of the complete \(k\) curve still means that a deployment rule for \(k\) requires inner grouped selection or an independent cohort. No curated external gene-set selection result is generated by this experiment.

Source files: `p0_8_within_fold_selection/p0_8_summary_gpu.json`, `p0_8_within_fold_selection/p0_8_within_fold_selection_gpu.csv`, `p0_8_within_fold_selection/p0_8_same_solver_comparison.json`, `p0_8_within_fold_selection/p0_8_same_solver_comparison.csv` and `predictions_gpu/*.npz`.

### Table S50 P0-10 shell/cloud conditional predictive gains

Models used identical outer folds and the same balanced logistic objective. P, S and C denote persistent, shell and cloud node blocks; endpoint-bootstrap intervals resample the 33 paired endpoint differences. The increments are not causal mediation effects and do not assign a unique variance share to correlated partitions.

| Model / contrast | Macro AP or mean increment | Endpoint 95% interval | Positive endpoints |
|---|---:|---:|---:|
| P | 0.505530 | — | — |
| S | 0.775760 | — | — |
| C | 0.758841 | — | — |
| PS | 0.776012 | — | — |
| PC | 0.758736 | — | — |
| SC | 0.793514 | — | — |
| PSC | 0.793459 | — | — |
| S given P: PS−P | +0.270482 | [+0.225802, +0.316034] | 33/33 |
| C given P: PC−P | +0.253205 | [+0.214068, +0.296753] | 33/33 |
| C given PS: PSC−PS | +0.017447 | [+0.009720, +0.026695] | 27/33 |
| S given PC: PSC−PC | +0.034723 | [+0.014940, +0.057029] | 27/33 |
| SC given P: PSC−P | +0.287929 | [+0.240906, +0.340827] | 33/33 |

Median across-drug Spearman correlations were 0.422 (IQR 0.375–0.501) for shell/cloud burden, 0.714 (IQR 0.640–0.817) for S-only/C-only OOF predictions, and 0.718 (IQR 0.639–0.817) for PS/C predictions. Per-endpoint isolate bootstrap intervals are in the machine-readable CSV.

Source files: `p0_10_shell_cloud_condition/p0_10_summary_gpu.json`, `p0_10_shell_cloud_condition/p0_10_condition_gains_gpu.csv`, `p0_10_shell_cloud_condition/design_gpu.json` and `predictions_gpu/*.npz`.

### Table S51 P0-9 retained AST metadata and generalization-test feasibility

The audit covered 266,659 BV-BRC AST records, 13,742 unique genomes and all 9,412 model-cohort genomes. Missing fields are retained as a separate category rather than imputed.

| Field / category | Count or conclusion |
|---|---:|
| Missing `testing_standard` | 92,650 |
| Missing `laboratory_typing_method` | 3,165 |
| Missing phenotype | 154,075 |
| CLSI standard strings before normalization | 110,755 |
| EUCAST standard strings before normalization | 54,500 |
| MIC method records | 109,783 |
| Disk-diffusion records | 75,328 |
| Broth-dilution records | 66,648 |
| Agar-dilution records | 11,551 |
| True submitting-laboratory field available | No |
| True specimen collection-year field available | No |
| `date_inserted` interpretation | Database insertion timestamp only |

The largest insertion-year categories were 2024 (102,624), 2025 (50,288), 2022 (40,455), 2026 (23,535) and 2017 (19,060). These values must not be interpreted as surveillance or specimen-collection years. Assay-standard and assay-method descriptions can support protocol-stratified sensitivity reporting, but cannot establish submission-laboratory or calendar-time generalization.

Source files: `p0_9_metadata_audit/p0_9_metadata_audit.json`, `testing_standard_counts.csv`, `laboratory_method_counts.csv`, `insertion_year_counts.csv` and `phenotype_counts.csv`.

### Table S52 P0-11 full-cohort fixed propagation and degree-preserving null

The analysis used 33 frozen endpoints and the same outer folds as P0-2/P0-3. All feature matrices had 22,319 columns and were fitted with the same CUDA L-BFGS balanced logistic objective. The true graph contained 45,355 unique undirected edges. The null graph was generated by 453,550 accepted double-edge swaps (468,537 proposals; acceptance 96.8%) and preserved the exact degree sequence.

| Arm / contrast | Macro AP or mean paired delta | 95% endpoint-bootstrap interval | Positive endpoints |
|---|---:|---:|---:|
| Direct binary presence | 0.793459 | — | — |
| True one-hop binary propagation | 0.784483 | — | — |
| Rewired one-hop binary propagation | 0.798002 | — | — |
| True propagation − direct | −0.008976 | [−0.017638, −0.000930] | 13/33 |
| Rewired propagation − direct | +0.004543 | [−0.003711, +0.012366] | 21/33 |
| True − rewired propagation | −0.013519 | [−0.019759, −0.007526] | 9/33 |

The propagated matrices had 93,141,039 (true) and 145,935,474 (rewired) nonzero entries, compared with 47,748,526 for direct presence. Thus equal column dimension did not imply equal activation density, feature correlation or effective regularisation. Intervals resample the 33 endpoint-level AP differences with 2,000 bootstrap draws; they are not ST-cluster intervals.

Source files: `p0_11_propagation_control/p0_11_summary_gpu.json`, `p0_11_propagation_control/p0_11_propagation_metrics.csv`, `p0_11_propagation_control/graph_design.json` and `predictions_gpu/*.npz`.

### Table S53 MEM667 repaired-run increment including C28

C28 (`SRR34729538`) was recovered after the MEM666 freeze. The R1 file had 12,644,565,362 bytes and MD5 `df94287dcaeb4e7018772de87174c40e`; R2 had MD5 `b8ba008114faf40d6c4547eee99e612f`; `gzip -t` passed for R1. MLST assigned ST131. Exact-depth reservoir sampling used 167,064,933 source pairs and retained 300,000 pairs; graph/linear assigned-read totals were 268,861 and 187,105.

| Representation / scope | n (R/S) | Graph AP | Linear AP | Delta | 95% interval |
|---|---:|---:|---:|---:|---:|
| Binary isolate R/S bootstrap | 667 (120/547) | 0.412557 | 0.225443 | +0.187114 | [+0.132000, +0.248852] |
| Log-count isolate R/S bootstrap | 667 (120/547) | 0.552701 | 0.227689 | +0.325013 | [+0.245890, +0.396895] |
| Binary known-ST clusters | 633 (112 R; 129 clusters) | 0.443580 | 0.270022 | +0.173558 | [+0.102023, +0.269114] |
| Binary missing-as-singleton | 667 (120 R; 163 clusters) | 0.447413 | 0.262027 | +0.185386 | [+0.115442, +0.276243] |
| Log-count known-ST clusters | 633 (112 R; 129 clusters) | 0.586460 | 0.314434 | +0.272026 | [+0.103287, +0.375684] |
| Log-count missing-as-singleton | 667 (120 R; 163 clusters) | 0.586332 | 0.301822 | +0.284510 | [+0.134718, +0.382342] |

At the default 0.5 threshold, graph sensitivity was 0.075 (binary) and 0.208 (log-count). At the locked approximately 80%-sensitivity internal operating point, graph PPV was 0.230 (binary) and 0.227 (log-count). This is a post-freeze completeness increment, not a rerun of P0-4c depth/background thinning or physical-mixture experiments.

**R10 attribution and estimator note.** The MEM667 binary score should not be interpreted as the isolated effect of adding C28. On the same 666-isolate denominator, the recovered/current scoring implementation gave graph AP approximately 0.412614; after adding C28 the 667-isolate value was 0.412557. Thus the small difference from the historical MEM666 value (0.407972) combines the repaired scoring/input batch and the added run, while C28 itself did not improve pooled AP. Pooled AP and bootstrap mean AP are distinct estimators: the intervals and any bootstrap-centred values are retained in `p0_4b_mem667_c28/st_cluster_bootstrap/` and must not be substituted for the pooled point estimates above.

Source files: `p0_4b_mem667_c28/p0_4b_metrics_long.csv`, `p0_4b_mem667_c28/p0_4b_details.json`, `p0_4b_mem667_c28/st_cluster_bootstrap/p0_4b_st_cluster_bootstrap.csv/.json`, `p0_4_real_depth/p0_4_mem667_summary.json`, `p0_4_real_depth/p0_4_mem667_bootstrap.json`, `p0_4_real_depth/mem_expand_predictions/mem667.npz` and `../../06_external/liverpool/p0_4_real_depth/c28_repair_evidence_300k/C28.npz`.

### Table S54 P0-12 strict fold-specific *K. pneumoniae* reference rebuild

The 355 genomes comprised 105 known ST groups and one pooled group of 22 ST-missing isolates (106 grouping units), arranged in five lineage-disjoint folds of 71 genomes (seed 2026122712). Each fold rebuilt PPanGGOLiN families, partitions, representative sequences and the minimap2 index from its 284 training genomes. Values are pooled out-of-fold average precision for persistent-plus-shell (PS) and persistent-only (P) models. Per-drug intervals are 2,000 lineage-cluster bootstrap draws; the macro interval resamples the ten paired endpoint deltas.

| Antibiotic | n | n_R | PS AP | P AP | Δ (PS−P) | Within-drug cluster 95% CI for Δ |
|---|---:|---:|---:|---:|---:|---:|
| ciprofloxacin | 255 | 171 | 0.934 | 0.840 | +0.093 | [+0.010, +0.286] |
| gentamicin | 236 | 86 | 0.721 | 0.336 | +0.385 | [+0.243, +0.456] |
| meropenem | 242 | 66 | 0.771 | 0.465 | +0.305 | [+0.191, +0.467] |
| cefepime | 245 | 139 | 0.870 | 0.600 | +0.270 | [+0.187, +0.376] |
| ceftazidime | 124 | 98 | 0.980 | 0.768 | +0.213 | [+0.106, +0.343] |
| amikacin | 256 | 52 | 0.808 | 0.590 | +0.218 | [+0.139, +0.439] |
| trimethoprim/sulfamethoxazole | 221 | 140 | 0.930 | 0.684 | +0.246 | [+0.178, +0.345] |
| ertapenem | 199 | 75 | 0.743 | 0.550 | +0.193 | [+0.018, +0.357] |
| piperacillin/tazobactam | 227 | 124 | 0.891 | 0.728 | +0.163 | [+0.079, +0.353] |
| levofloxacin | 205 | 117 | 0.947 | 0.827 | +0.120 | [+0.058, +0.295] |
| **Macro mean** |  |  | **0.859** | **0.639** | **+0.221** | endpoint bootstrap [+0.171, +0.273] |

All ten endpoint deltas were positive and all per-drug cluster intervals excluded zero. Fold-specific family counts were 21,068–32,457; persistent and shell counts were 4,164–4,246 and 3,764–4,001, respectively. The lower total family count in fold 2 arose from its cloud partition; its persistent/shell counts remained comparable. Exact values and group counts are in `p0_12_kp_strict_metrics.csv`, `p0_12_kp_strict_summary.json`, `p0_12_endpoint_bootstrap.json`, `fold_assignment.json`, `global_folds.csv` and `work/fold_*/reference_done.json`.

The earlier cohort-wide masking experiment (Table S30 and Table S40) did not rebuild family coordinates within folds and remains a leakage/mask-activity audit rather than the strict P0-12 estimator.

### Table S55 P0-13 same-sample, same-fold XGBoost baseline

P0-13 used the P0-7 canonical strict labels, 33 endpoints and lineage groups and loaded the exact fold vectors saved in the P0-7 out-of-fold NPZ files; row order, labels and folds were verified before fitting. The R10 fold audit reported zero mismatches across 33 LR graph/linear comparisons and 66 LR/XGB graph/linear comparisons. All models used pooled out-of-fold predictions and average precision. XGBoost 3.4.2 used fixed hyperparameters (300 trees, depth 6, learning rate 0.05, subsample 0.8, column subsample 0.2, minimum child weight 2, \(L_2=1\)); no outer-test tuning was performed. The archived base-layer `p0_13_same_protocol_baselines/` directory contains the earlier fold-mismatched run (macro AP 0.8748 for XGB graph and 0.6272 for XGB linear) and is retained for provenance only; the R10 values in this table come from the exact P0-7-fold rerun in the `r10_lrfold` overlay and are certified by `r10_fold_alignment_audit.json`.

| Model or paired contrast | Macro AP / mean Δ | Endpoint-bootstrap 95% CI | Positive endpoints |
|---|---:|---:|---:|
| LR graph | 0.799022 | — | — |
| XGBoost graph | 0.873649 | — | — |
| XGBoost linear | 0.633058 | — | — |
| LR linear | 0.577296 | — | — |
| XGBoost graph − LR graph | +0.074627 | [+0.056818, +0.095812] | 33/33 |
| XGBoost graph − XGBoost linear | +0.240591 | [+0.198631, +0.284454] | 33/33 |
| XGBoost graph − LR linear | +0.296353 | [+0.248335, +0.350323] | 33/33 |

At per-drug lineage-cluster bootstrap intervals (1,000 draws), the XGBoost-graph versus LR-graph interval crossed zero for kanamycin (Δ +0.013932; CI [−0.011866, +0.039927]) and nalidixic acid (Δ +0.002930; CI [−0.019577, +0.027688]). Every per-drug lineage interval for XGBoost graph minus XGBoost linear was positive. Full per-drug AP values and intervals are in `p0_13_same_protocol_metrics.csv`; per-endpoint bootstrap details are in `p0_13_details.json`.

This is a fixed tree-ensemble sensitivity baseline, not a tuned XGBoost/LightGBM comparison and not a KMA/ARIBA/CARD gene-detection benchmark. Published metrics from different cohorts, labels, folds or AP definitions were not pooled.

R10 source files in the Source Data overlay: `r10_overlay/p0_13_same_protocol_baselines_r10_lrfold/p0_13_same_protocol_summary.json`, `p0_13_same_protocol_metrics.csv`, `p0_13_details.json`, `endpoint_design.json`, `fit_complete.json`, `progress.json` and `predictions_xgb/*.npz`; fold audit: `r10_primary_canonical/r10_fold_alignment_audit.json`. The historical `p0_13_same_protocol_baselines/` paths in the R9 base archive are superseded provenance and do not supply the values above.

### Table S56 P0 machine-readable output manifest

| Result family | Primary directory | Reproducible entry script |
|---|---|---|
| P0-1 endpoint audit and cluster intervals | `data/05_results/wp24_p0_controls/p0_1_endpoints/` | `src/scripts/wp24_p0/p0_1_*.py` |
| P0-2/P0-3 selection and dimension controls | `data/05_results/wp24_p0_controls/p0_2_3_dimension_prevalence/` | `src/scripts/wp24_p0/p0_2_3_*.py` |
| P0-4a MEM666 external and ST bootstrap | `data/05_results/wp24_p0_controls/p0_4_external_panel_mem666/` | `src/scripts/wp24_p0/p0_4a_*.py`, `p0_4_st_cluster_bootstrap.py` |
| P0-4b corrected read-aware models | `data/05_results/wp24_p0_controls/p0_4b_read_aware_mem666_binaryfix/` | `src/scripts/wp24_p0/p0_4b_read_aware.py` |
| P0-4c depth/background and ST intervals | `data/05_results/wp24_p0_controls/p0_4c_depth_background_mem666_binaryfix/` | `p0_4c_depth_background.py`, `p0_4c_background_effects.py`, `p0_4c_st_cluster_bootstrap.py` |
| MEM667 repaired-C28 increment | `data/05_results/wp24_p0_controls/p0_4b_mem667_c28/` and `p0_4_real_depth/` | `p0_4_raw_depth_map.py`, `p0_4b_read_aware.py`, `p0_4b_st_cluster_bootstrap.py`, `p0_4_mem_expand_predict.py` |
| P0-5 rebuilt budgets | `data/05_results/wp24_p0_controls/p0_5_budget_rebuild/` | `src/scripts/wp24_p0/p0_5_*.py` |
| P0-6 reference resampling | `data/05_results/wp24_p0_controls/p0_6_reference_resampling/` | `src/scripts/wp24_p0/p0_6_*.py` |
| P0-7 canonical-label retraining | `data/05_results/wp24_p0_controls/p0_7_canonical_retrain/` | `p0_7_gpu.py`, `p0_7_canonical_retrain.py` |
| P0-8 fold-local selection | `data/05_results/wp24_p0_controls/p0_8_within_fold_selection/` | `p0_8_gpu.py`, `p0_8_same_solver_compare.py` |
| P0-9 metadata audit | `data/05_results/wp24_p0_controls/p0_9_metadata_audit/` | `p0_9_metadata_audit.py` |
| P0-10 conditional partition gains | `data/05_results/wp24_p0_controls/p0_10_shell_cloud_condition/` | `p0_10_gpu.py`, `p0_10_shell_cloud_condition.py` |
| P0-11 propagation/topology control | `data/05_results/wp24_p0_controls/p0_11_propagation_control/` | `p0_11_propagation_gpu.py` |
| P0-12 strict fold-specific KP rebuild | `data/05_results/wp24_p0_controls/p0_12_kp_strict/` | `p0_12_kp_strict_folds.py`, `run_p0_12_parallel.sh`, `p0_12_postprocess.py` |
| P0-13 exact-saved-fold XGBoost baseline (R10 values) | `r10_overlay/p0_13_same_protocol_baselines_r10_lrfold/` in Source Data; local `p0_13_same_protocol_baselines/` current outputs | `p0_13_xgb_same_protocol.py` |
| R10 canonical primary metrics and fold audit | `r10_primary_canonical/` in Source Data | `r10_build_primary_canonical.py`, `r10_recompute_s41_distance.py` |
| R10 display-item index and package manifest | `paper_r10/R10_source_data_display_manifest.csv`, `R10_MANIFEST.json` | `r10_make_display_manifest.py`, `build_r10_packages.py` |

Per-isolate predictions, fold identifiers, thresholds, progress JSON files and atomic CSV/JSON outputs are retained in these directories. The reported MEM666 complete-case analysis excludes C28 (`SRR34729538`). Its R1 file was subsequently recovered as a 12,644,565,362-byte transfer with MD5 `df94287dcaeb4e7018772de87174c40e` and passed `gzip -t`; R2 has MD5 `b8ba008114faf40d6c4547eee99e612f`. Repaired remapping and any MEM667 increment are retained separately and do not overwrite the frozen MEM666 results.

---

## Supplementary Methods

### P0 audit and perturbation protocols

Endpoint normalization used a versioned synonym map and preserved both strict-conflict and majority-vote outputs. P0-2/P0-3 used the same sparse matrices, frozen grouped folds, balanced logistic-regression objective and lbfgs settings. Prevalence controls selected columns using only training-fold labels for the supervised/global variants as specified in the run metadata; random and coordinate-matched controls did not use test labels. Drug bootstrap units were endpoint columns; hierarchical bootstrap sampled drugs and then ST clusters within selected drugs.

P0-4 exact-depth mapping used deterministic paired reservoir sampling and the same minimap2 best-hit parameters as the primary pipeline. ST assignment used MLST 2.35.0 with the explicit *E. coli* Achtman scheme. The binary count representation is \(1[c>0]\); sparse matrices set nonzero data values to one and dense arrays use `(counts > 0).astype(uint8)`, avoiding integer wraparound. The log representation is \(\log(1+c)\). P0-4c thinned already assigned counts with binomial sampling and added thinned background counts; it did not rerun alignment. The post-freeze MEM667 analysis remapped only recovered C28 and recomputed binary/log-count external metrics and ST intervals in an isolated output directory; it did not regenerate P0-4c scenarios. P0-5 rebuilt family graphs, partitions, representatives and mapping indexes for each selected genome budget. P0-6 repeated the complete reference construction for five independent random `k=40` genome sets.

P0-7 used strict canonical genome–drug pairs, regenerated five lineage-grouped folds and refitted graph and linear models with a CUDA L-BFGS implementation of the same balanced \(L_2\) logistic objective. Per-drug intervals used 1,000 stratified R/S bootstrap draws; ST intervals resampled known sequence-type groups. P0-8 computed ANOVA \(F\) scores using only each outer training fold, selected the top \(k\) graph nodes, and refit the balanced probe; \(k\) was evaluated on a fixed grid rather than chosen by nested validation. P0-9 is a descriptive audit of retained metadata fields and does not infer missing laboratory identities or collection dates. P0-10 fitted persistent (P), shell (S), cloud (C) and their union feature blocks under identical outer folds, and reports predictive increments such as \(C\mid PS\) and \(S\mid PC\), together with Spearman collinearity summaries. These conditional increments are not causal mediation effects and do not identify a unique biological partition contribution when blocks are correlated. P0-11 compared direct presence with binary one-hop propagation on the true graph and on a degree-preserving double-edge-swapped null using identical 22,319 columns, frozen folds and solver. Because rewiring changes neighbourhood overlap and propagated-feature density, it is a fixed-filter control rather than a density-matched or learned-GNN benchmark. P0-12 split 355 *K. pneumoniae* genomes into 105 known ST groups plus one pooled group of 22 ST-missing isolates and rebuilt PPanGGOLiN, partitions, representative sequences and minimap2 indexes separately for each training fold. Simulated reads from both training and test genomes were mapped to the corresponding fold-specific node space; logistic models used fixed settings and PS/P feature masks. Within-drug intervals resampled lineage groups, while the macro interval resampled paired drug endpoints. P0-13 used the same P0-7 samples and labels and loaded the saved P0-7 fold vectors to fit fixed XGBoost histogram-tree models on graph and linear binary matrices; row, label and fold equality was audited before aggregation. Hyperparameters were not selected using outer-test folds; `scale_pos_weight` was recomputed in every training fold. Endpoint macro intervals resampled the 33 paired differences, while per-drug intervals resampled ST/singleton groups. This baseline does not reproduce KMA, ARIBA, CARD/RGI, LightGBM-tuned or PanKA pipelines and therefore does not replace a same-protocol gene-caller benchmark.

### Anchoring parameters

All minimap2 short-read anchoring uniformly uses `-N 30 --secondary=yes`, retaining multiple candidates and taking the best match per read; the node-representative index is built with `-k15 -w10`. Nanopore long-read anchoring uses `-x map-ont`. The linear control uses the same engine and parameters, with the reference sequence as the only difference.

### Fixed graph filters

The earlier eight-drug gain decomposition used a precomputed symmetrically normalised adjacency matrix:

\[
\hat A = D^{-1/2}(A+I)D^{-1/2}
\]

One- and two-hop smoothing took \(\hat A X\) and \(\hat A^2 X\), and the appended representations increased column count. P0-11 instead used a full-cohort, equal-column binary neighbour indicator without self-loops and a degree-preserving rewired graph. Neither family contains learned parameters; propagation changes feature correlation, activation density and the effective optimisation problem. These experiments therefore do not isolate adjacency topology from all feature-space effects and do not benchmark learned message passing, attention or adaptive edge weights.

### Label cleaning

The node-annotation task retains only CARD protein-homology models, requiring identity ≥ 0.9, query coverage ≥ 0.9 and target coverage ≥ 0.8, aggregated by specific AMR gene family and excluding core superfamilies appearing in more than half of the genomes. After cleaning, 33 CARD-derived acquired-resistance gene-family annotation classes and 91 accessory virulence-factor classes remain. These 33 annotation classes are distinct from the 33 antibiotic phenotype endpoints used for resistance prediction; the matching count is coincidental. Each positive annotation label is traceable to a specific ARO or VFG entry.

### Calibration protocol

Probability calibration uses nested five-fold cross-validation: outer folds are the same lineage-grouped folds used for prediction and hold out test samples; inner calibration folds are ordinary sample-level folds within each outer training set and fit Platt (sigmoid) or isotonic calibrators before application to the outer test set. Thus calibrators never use outer-test labels, although related STs can occur across an inner calibration split. The inner split affects only probability calibration, not the outer AP evaluation; a fully ST-grouped nested calibration remains a future sensitivity analysis.

### Computing environment

Graph construction and anchoring run in the WSL Ubuntu conda environment `panpath-graph`, containing minigraph, PPanGGOLiN, MMseqs2, minimap2 and seqkit. The R10 P0-7 CUDA logistic refits and exact-fold P0-13 XGBoost reruns used WSL Ubuntu Python 3.11.18 with NumPy 2.4.6, pandas 3.1.2, SciPy 1.17.1, scikit-learn 1.9.1, XGBoost 3.4.2 and PyTorch 2.5.1+cu121 (CUDA 12.1) on a 24 GB GPU; these versions are pinned in `environment/requirements-wsl-p0-ml-lock.txt`. General CPU-side aggregation, plotting and audit scripts were also run on Windows Python 3.13 with the separate `environment/requirements-lock.txt` environment. The two lock files have distinct responsibilities and should not be merged into one platform-specific freeze.

### Reference-coordinate scaling and learning curves (S1)

The 25 frozen configurations share one evaluation pipeline. The three discrete partitions use the persistent, persistent-plus-shell and all node masks. The ten prevalence-ranked masks keep the top \(p\%\) of nodes ordered by construction prevalence, and the twelve random masks draw three independent node permutations at four fractions. Each mask is evaluated under the identical grouped folds, balanced logistic regression and average-precision metric, reporting node fraction, mean genome coverage, macro AP and per-task AP. For six representative masks the out-of-fold probabilities are retained and a paired isolate-level bootstrap draws 1,000 aligned resamples (one RNG stream, seed 20261223), giving percentile 95% intervals for macro AP and for every per-task AP; these intervals are reported in Table S34.

### Mechanism decomposition and applicability domain (S2, S4)

The per-task gain is regressed on baseline AP to quantify baseline compensation. Tasks are grouped by resistance mechanism (acquired mobile-element determinants versus chromosomal point mutations), and the mechanism contrast uses a label-permutation test that shuffles mechanism assignments 1,000 times. The partition signal share attributes the magnitude of node signals to persistent, shell and cloud nodes. The applicability-domain classifier labels each task robust, moderate or boundary from its internal gain and external confidence interval, and the gain predictor is fitted on baseline AP, shell and cloud signal and a quinolone indicator, evaluated by leave-one-out cross-validation.

### Submodular reference selection (S5)

The genome–node membership matrix is binary. The facility-location objective counts the nodes covered by a selected genome set and is maximised by a greedy rule that adds the genome with the largest marginal coverage; monotonicity and submodularity give the \(1-1/e\) approximation guarantee. The control is twenty independently sampled random genome subsets at each matched budget (RNG stream seeded by \(1000+k\)); every mask is evaluated under the frozen grouped-CV pipeline over all 33 tasks, and the random mean, standard deviation, 2.5–97.5 percentile interval and the empirical percentile of the greedy score are recorded. Parallel workers hold the full presence matrix once through an initializer and run single-threaded BLAS with the thread limits fixed before the numerical libraries are imported, keeping six processes from oversubscribing the processor. The node-coverage curve records the cumulative covered nodes for all 308 greedy steps, and the complete 60 subset scores appear in Table S35.

### S. aureus strict per-fold inductive protocol (S6b)

The *S. aureus* evidence uses the same PPanGGOLiN, minimap2 and wgsim toolchain as the *E. coli* workflow, and multilocus sequence types are assigned from the whole-genome assemblies. All isolates sharing a sequence type form one lineage group, and each untyped isolate forms its own singleton group; the 111 groups are greedily packed into five balanced folds of 80 isolates. Within each fold the entire reference is rebuilt from the 320 training isolates: the PPanGGOLiN family graph, its persistent–shell–cloud partition, the representative sequences and the minimap2 anchoring index. The 80 held-out isolates are then mapped onto that training-only index, so a gene private to the test set has no node and produces no feature. The five independently built references contain 7,012–7,569 nodes. No test genome contributes to family clustering, partition, representative selection or anchoring at any stage; the only shared quantity across folds is the fixed fold assignment. Carriage-return characters from CRLF cohort files are removed before file paths are constructed, and every evidence file is validated to contain non-zero reads.
