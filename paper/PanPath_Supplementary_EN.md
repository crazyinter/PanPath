# PanPath — Supplementary Information

> This supplement contains the supplementary figures, supplementary tables and additional method details beyond the main text. Supplementary Figures are numbered S1–S8. Supplementary Tables run S1–S27, with Table S6b inserted after Table S6 and Table S25b after Table S25, matching the citations in the main text.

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

Across seven comparison genomes, the graph and linear reference are nearly tied in the persistent partition, while the graph leads by a wide margin in the shell and cloud partitions. The node space visible to the graph occupies 82.6% of the full graph, against only 18.4% for the linear reference.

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

---

## Supplementary Tables

### Table S1 Complete grouped-CV AUPRC data for all 33 antibiotics

Under ST grouping, the pangenome-graph AUPRC exceeds the linear reference for every one of the 33 antibiotics.

| Antibiotic | n | Resistant | Graph AUPRC | Linear AUPRC |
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

Weighting families by these frequencies gives 3,277 × 0.994 + 6,082 × 0.204 + 12,960 × 0.008 ≈ 4,604 expected distinct families per isolate, consistent with the observed mean of about 4,766 genes per isolate once multi-copy genes are included. The earlier values 0.49 and 0.09 were inconsistent with the presence matrix and produced an impossible weighted count.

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

Methods are grouped by pipeline, with numbers corresponding to the main-text references. The table states the inputs each method can observe and where its chain stops; it does not rank methods on a common dataset, and harmonised numerical comparisons are reported in Tables S19 and S24.

| Method (ref.) | Source | Core idea | Endpoint task | Key difference from PanPath |
|---|---|---|---|---|
| PanTax [25] | Genome Res 2026, DOI:10.1101/gr.280858.125 | Pangenome graph + linear optimisation for strain-level abundance | Species classification and quantification | No resistance phenotype; PanPath reaches antibiotic-level phenotype |
| Argo [26] | Nat Commun 2025;16:1744 | Long-read overlap to label read clusters collectively | Species-level ARG attribution | Relies on long reads; PanPath targets short-read clinical samples |
| MetaCC [27] | Nat Commun 2023;14:6231 | Hi-C graph normalisation + Leiden binning | Metagenomic binning | Requires Hi-C data; focused on reconstruction rather than phenotype |
| Roary [30] | Bioinformatics 2015;31:3691 | CD-HIT + MCL for rapid pangenome clustering | Gene-family construction | High fragmentation; no annotation or clinical inference |
| Panaroo [31] | Genome Biol 2020;21:180 | Graph correction with paralog control for pangenomes | Gene-family construction | Ends at graph construction; no phenotype extension |
| ggCaller [32] | Genome Res 2023;33:1622 | Gene calling and clustering on a population de Bruijn graph | Graph-based gene annotation | Focused on gene calling; no clinical read phenotype chain |
| PanTA [33] | Genome Biol 2024;25:209 | Progressive clustering for high-speed pangenome resources | Gene-family construction | Emphasises speed; no downstream phenotype |
| PGAP2 [34] | Nat Commun 2025;16:9865 | Pangenome toolkit based on fine-grained feature networks | Gene-family construction | One-stop graphing; no clinical resistance chain |
| PhiGnet [35] | Nat Commun 2024;15:6601 | Statistics-informed graph network (evolutionary coupling + residue communities) | Protein function prediction | Protein residue graph, not sequence pangenome coordinates |
| GAT-GO [36] | Brief Bioinform 2022;23:bbab502 | Predicted structure + graph attention for GO annotation | Protein function prediction | Single-gene annotation; no clinical reads |
| FunGeneTyper [37] | Brief Bioinform 2024;25:bbae319 | Adapter + protein language model for scalable function classification | Protein function classification | Single-gene level; no community attribution or phenotype chain |
| HMD-ARG [38] | Microbiome 2021;9:40 | Hierarchical multi-task CNN for ARG annotation | ARG annotation | Limited short-read performance; no mixed-community attribution |
| DeepARG [39] | Microbiome 2018;6:23 | Homology distance + deep learning for ARG prediction | ARG annotation | Single-gene level; no target-species attribution |
| Davies et al. [40] | Micro Genom 2023;9:mgen001151 | Concordance evaluation of four short-read genotyping methods | Method benchmark | Evaluates existing tools; proposes no new framework |
| KMA [41] | BMC Bioinformatics 2018;19:307 | k-mer anchoring + ConClave multi-mapping resolution | Read alignment | Focused on alignment; no phenotype inference |

### Table S8 Probability calibration results (pooled, eight antibiotics)

These are pooled results on a 2,000-isolate sampling frame across eight antibiotics. The outer loop groups isolates by sequence type and the inner loop uses ordinary five-fold splits to fit the calibrator, so the inner folds are not sequence-type isolated; the calibrator is fitted only on training folds and never touches the samples it calibrates. Calibration changes the probability scale and does not by itself establish a clinical-report use.

| View | Method | ECE | Brier |
|---|---|---|---|
| Graph | Uncalibrated | 0.0667 | 0.0895 |
| Graph | Platt | 0.0123 | 0.0802 |
| Graph | Isotonic | 0.0154 | 0.0807 |
| Linear | Uncalibrated | 0.1293 | 0.1721 |
| Linear | Platt | 0.0369 | 0.1339 |
| Linear | Isotonic | 0.0552 | 0.1374 |

Platt scaling reduces the pooled graph ECE from 0.0667 to 0.0123 and Brier from 0.0895 to 0.0802. Calibration does not improve every task: for meropenem the graph average precision moves from 0.1694 uncalibrated to 0.1396 after Platt and 0.0921 after isotonic calibration, showing that correcting the probability scale can lower a ranking metric on a rare endpoint. These values therefore describe calibration error and Brier change rather than readiness for a clinical report.

### Table S9 Detection limit and phenotype accuracy on dense abundance gradients

At one million total reads under ideal simulated conditions, most gradients from 0.8% abundance give 6/6 phenotypes, with 5/6 arising from single-point random-downsampling fluctuation. These ideal-simulation values are not comparable to the real-read results in Table S5, where sequencing error, GC bias and a complex background raise the proportion at which all six calls are correct; neither set defines a clinical threshold.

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

| Antibiotic | Graph AUROC | Graph AUPRC | Graph balAcc | Linear AUROC | Linear AUPRC | Linear balAcc |
|---|---|---|---|---|---|---|
| amoxicillin | 0.805 | 0.963 | 0.768 | 0.615 | 0.919 | 0.549 |
| amoxycillin_clavulanic_acid | 0.679 | 0.925 | 0.595 | 0.360 | 0.824 | 0.373 |
| cefepime | 0.887 | 0.791 | 0.746 | 0.783 | 0.566 | 0.720 |
| ceftazidime | 0.920 | 0.864 | 0.856 | 0.813 | 0.639 | 0.745 |
| ciprofloxacin | 0.935 | 0.926 | 0.877 | 0.924 | 0.896 | 0.866 |
| gentamicin | 0.876 | 0.829 | 0.801 | 0.712 | 0.461 | 0.656 |
| meropenem | 0.866 | 0.487 | 0.774 | 0.743 | 0.122 | 0.641 |

After removing the unsupported chloramphenicol row, the arithmetic mean of the seven remaining graph AUPRC values is 0.8265 versus 0.6323 for the linear values. This is a row-deletion sensitivity check on the harmonised subset, not a replacement for the main-text mean, and it does not re-verify the remaining endpoints or model version.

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

**S18 (continued). Paired expanded–single-reference AP differences and grouped bootstrap intervals.** Differences are the per-task expanded-workflow AP minus the single-reference AP from the table above; intervals use 5,000 ST-group resamples (seed 20261222), with untyped isolates treated as singleton groups.

| Task | n | AP difference | 95% CI (ST-group bootstrap) |
|---|---|---|---|
| AMC | 724 | +0.130 | [+0.066, +0.166] |
| AMP | 719 | +0.027 | [+0.016, +0.057] |
| FOX | 718 | +0.086 | [+0.004, +0.164] |
| CIP | 721 | +0.027 | [−0.030, +0.070] |
| ETP | 697 | +0.545 | [+0.390, +0.637] |
| GEN | 731 | +0.487 | [+0.384, +0.548] |
| MEM | 667 | +0.183 | [+0.114, +0.301] |
| TZP | 634 | +0.484 | [+0.292, +0.565] |

The macro-mean AP is 0.7721 for the expanded workflow and 0.5259 for the single-reference workflow, a difference of +0.2461. The macro-difference interval is [+0.1945, +0.2690] under ST-group resampling and [+0.2193, +0.2680] under isolate resampling. Seven of the eight per-task intervals exclude zero; the ciprofloxacin interval spans zero. The ertapenem, gentamicin and piperacillin/tazobactam differences together account for about 77% of the sum of the eight differences, while the mean difference across the remaining five tasks is +0.091. Meropenem retains a sensitivity of 8.3% (10 of 120 resistant isolates detected) at the fixed threshold, alongside a specificity of 98.35%.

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

The graph wins AUPRC 10/10, with a mean gain of +0.212; the KP cohort contains 106 distinct STs and 22 isolates with unknown ST, and grouped CV is partitioned by ST.

### Table S21b Per-task paired differences for fixed neighbourhood features (average precision)

The decomposition file stores task-level summaries but no per-isolate predictions for the hop branches, so the eight related tasks are not independent replicates and no per-isolate paired interval can be constructed; the values are descriptive and use the same fixed filter as main-text Table 2.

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

After shuffling, AUROC falls everywhere to 0.415–0.562 (chance level 0.5), and shuffled AUPRC converges to the positive rate (e.g. ampicillin 0.637 ≈ 0.619, tetracycline 0.764 ≈ 0.724). Three shuffles per antibiotic are averaged; subset seed 77, LR uses liblinear with sparse CSR. The linear view likewise returns to chance (e.g. shuffled ciprofloxacin AUROC 0.461). This control tests whether the model fits accidental label–feature combinations; it does not rule out genuine associations carried by lineage, submitting laboratory, sampling year or the composition of the antibiotic panel, all of which are preserved under permutation. Sequence-type grouping addresses clonal leakage but cannot remove every such confounder.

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

### Table S24 Same-endpoint comparison with prior *E. coli* resistance-prediction studies

Both studies predict the same binary endpoint (resistant vs susceptible) from whole-genome data but use their own cohorts, labels and protocols. Their reported numbers are operating-point metrics (accuracy, precision, recall, F1); they are not curve areas and are not re-scaled into the harmonised measurements.

| Study | Observable inputs | Test objects and protocol | Reported operating-point result |
|---|---|---|---|
| Moradigaravand et al. 2018 [44] | Gene presence/absence, population structure, isolation year, core polymorphism | 1,936 E. coli, 11 antibiotics, held-out split; gradient-boosted decision trees | Mean accuracy 0.91 (range 0.81–0.97); population structure alone 0.79; best models use gene presence on all 11 |
| Do et al. (PanKA) 2024 [45] | Gene presence matrix, AMR protein k-mer, core gene amino-acid variants | E. coli and K. pneumoniae, 20 antibiotics, LightGBM; PanTA progressive mode integrates query genomes into the pangenome | Higher F1 than k-mer and PanPred on 9 of 11 E. coli endpoints; the progressive pangenome step is a transductive component absent from the frozen PanPath reference |

The two studies differ from PanPath in cohort size, antibiotic panel and reference construction, so the table states what each method can observe rather than ranking them on a shared number. PanPath uses a frozen independent reference; the construction and CV BioSamples show no overlap on the 4,261 isolates with an auditable BioSample (Tables S25–S25b), whereas PanKA's progressive pangenome includes the query genome.

### Table S25 Reference–cohort overlap audit

| Quantity | Count |
|---|---|
| Construction genomes (independent NCBI complete genomes) | 308 |
| CV cohort genomes | 9,412 |
| Construction genomes found anywhere in BV-BRC | 133 |
| Construction genomes inside the CV cohort | 0 |
| Transductive test genomes used in reference construction | 0 |

The label-free reference shares no genome with the CV cohort, confirming a frozen independent reference rather than a transductive setting. Reproducible through verify_reference_independence.py; machine-readable report in data/05_results/wp16_stats/reference_independence.json.

### Table S25b Cohort accession matching status

The 9,412 CV isolates split into three matching states against the accession records.

| Matching state | Isolates |
|---|---|
| Non-empty BioSample accession | 4,261 |
| Genome id present but no BioSample | 4,322 |
| No identifier found in accession records | 829 |
| Total | 9,412 |

The zero-overlap conclusion applies to the 4,261 isolates with a non-empty BioSample; the 5,151 isolates without a resolvable BioSample (4,322 + 829) cannot be tested for overlap by that route.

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

### Table S27 PanKA-style gradient-boosting comparator under an identical protocol

Average precision on the same 22,319-family presence matrices and frozen folds, comparing the published logistic regression (LR) with an in-fold chi-square-selected gradient-boosting learner (LGB). Rows are ordered by LGB expanded-workflow average precision. The expanded workflow exceeds the single-reference workflow on all 33 tasks under both learners.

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

## Supplementary Methods

### Anchoring parameters

All minimap2 short-read anchoring uniformly uses `-N 30 --secondary=yes`, retaining multiple candidates and taking the best match per read; the node-representative index is built with `-k15 -w10`. Nanopore long-read anchoring uses `-x map-ont`. The linear control uses the same engine and parameters, with the reference sequence as the only difference.

### Fixed graph filter

The gain decomposition uses a precomputed symmetrically normalised adjacency matrix:

\[
\hat A = D^{-1/2}(A+I)D^{-1/2}
\]

One- and two-hop smoothing take \(\hat A X\) and \(\hat A^2 X\) respectively. The filter contains no learnable parameters, but applying it changes both the feature columns and the number of coefficients fitted by the downstream linear probe, so the comparison does not isolate adjacency topology from the resulting change in the feature space.

### Label cleaning

Acquired-resistance labels retain only CARD protein-homology models, requiring identity ≥ 0.9, query coverage ≥ 0.9 and target coverage ≥ 0.8, aggregated by specific AMR gene family and excluding core superfamilies appearing in more than half of the genomes. After cleaning, 33 acquired-resistance families and 91 accessory virulence factors remain, each positive label traceable to a specific ARO or VFG entry.

### Calibration protocol

Probability calibration uses nested five-fold cross-validation: outer folds hold out test samples, and inner folds fit Platt (sigmoid) or isotonic calibrators on the training set before applying them to the outer test. Calibrators never touch the samples they calibrate, avoiding calibration leakage.

### Computing environment

Graph construction and anchoring run in the WSL Ubuntu conda environment panpath-graph, containing minigraph, PPanGGOLiN, MMseqs2, minimap2 and seqkit; model training runs in the panpath-ml environment, containing PyTorch, scikit-learn, SciPy and Matplotlib, on a 24 GB GPU.
