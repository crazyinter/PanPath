# PanPath — Supplementary Information

> This supplement contains the supplementary figures, supplementary tables and additional method details beyond the main text. Supplementary Figures are numbered S1–S8 and Supplementary Tables S1–S23, with numbering matching the citations in the main text one-to-one.

---

## Supplementary Figures

### Figure S1 Structural partition of nodes by background interpretability

Of the 22,319 nodes in the full graph, 19,040 are *E. coli*-specific nodes (unexplainable by the genomes of nine background species) and 3,279 are taxonomically ambiguous nodes (explainable by closely related Enterobacteriaceae). Specific nodes are the reliable carrier for species detection and abundance estimation, while ambiguous nodes are handled by soft attribution.

> Display file: data/05_results/figures/wp6_structure.png

### Figure S2 Linear relationship between the specific-node read fraction and true abundance

Across seven mock abundance gradients, the read fraction on specific nodes and the true *E. coli* abundance lie almost perfectly on y = x in log coordinates. After calibration the abundance error at every gradient is no more than 0.0007, with negative background noise of about 0.05%.

> Display file: data/05_results/figures/wp6_abundance.png

### Figure S3 False-positive nodes: unfiltered baseline versus DLE attribution

The unfiltered baseline consistently produces about 590 false-positive nodes per sample, and DLE attribution reduces this to 30–63, a reduction of about 90%, while true-node recall stays above 0.97 at intermediate and high abundance.

> Display file: data/05_results/figures/wp6_fp.png

### Figure S4 Heat map of phenotype inference on mock communities

After depth normalisation, phenotype accuracy across attributable samples is 29/30, with all samples at or above 5% abundance correct. The single error is gentamicin at 1% abundance (insufficient target coverage); the negative and 0.1% samples are marked n/a and receive no erroneous attribution.

> Display file: data/05_results/figures/wp6_phenotype.png

### Figure S5 Three-partition coverage and node coverage of the graph versus linear reference

Across seven holdout genomes, the graph and linear reference are nearly tied in the persistent partition, while the graph leads strongly in the shell and cloud partitions; the node space visible to the graph occupies 82.6% of the full graph against only 18.4% for the linear reference.

> Display files: data/05_results/figures/wp3_partition.png and wp35_coverage.png

### Figure S6 Enrichment of known resistance nodes and functional retrieval

The top-50 coefficient nodes for each antibiotic are enriched 30–68-fold for CARD known resistance nodes. Functional nearest-neighbour retrieval on the graph representation reaches R@1 of 0.642 and R@5 of 0.766, above ESM-only, supporting neighbour-based completion of unannotated nodes.

> Display file: data/05_results/figures/wp35_interpretation.png

### Figure S7 Agreement of community abundance estimates with true values

Using a real premature-infant faecal community as background with spiked-in real sequencing reads from the target strain, estimated and true abundance lie on y = x across six gradients with no systematic bias, showing that specific-read calibration holds under real sequencing error and GC bias.

> Display file: data/05_results/figures/wp6_real_abundance.png

### Figure S8 Node convergence and resistance probabilities for real nanopore long reads

Across four real ONT replicate runs of the same *E. coli* sample at different depths, the number of graph-anchored nodes rises from 589 to 4,982 and stays above the linear reference throughout. Resistance probabilities converge with depth: strong signals (AMP R; MEM/FOX/ETP S) are consistent at all depths, while weak signals (AMC/CIP) are correct only in the deepest run.

> Display file: data/05_results/figures/wp10_nanopore_convergence.png

---

## Supplementary Tables

### Table S1 Complete grouped-CV AUPRC data for all 33 antibiotics

Under ST grouping, the pangenome-graph AUPRC is higher than the linear reference for every one of the 33 antibiotics.

| Antibiotic | n | Resistant | Graph AUPRC | Linear AUPRC |
|---|---|---|---|---|
| ciprofloxacin | 7966 | 2410 | 0.863 | 0.726 |
| gentamicin | 7934 | 1219 | 0.840 | 0.331 |
| ceftazidime | 7633 | 1205 | 0.768 | 0.386 |
| cefotaxime | 7269 | 1751 | 0.878 | 0.497 |
| ampicillin | 7177 | 4270 | 0.957 | 0.780 |
| piperacillin/tazobactam | 6406 | 504 | 0.484 | 0.163 |
| meropenem | 6471 | 100 | 0.236 | 0.058 |
| trimethoprim/sulfamethoxazole | 4741 | 1900 | 0.889 | 0.617 |
| cefuroxime | 4678 | 712 | 0.631 | 0.319 |
| amoxicillin/clavulanic acid | 4406 | 1481 | 0.673 | 0.435 |
| imipenem | 2307 | 138 | 0.709 | 0.282 |
| nalidixic acid | 1769 | 734 | 0.895 | 0.726 |
| aztreonam | 1756 | 618 | 0.777 | 0.600 |
| cefepime | 1742 | 491 | 0.670 | 0.464 |
| cefoxitin | 1720 | 486 | 0.785 | 0.471 |
| tobramycin | 1666 | 383 | 0.759 | 0.394 |
| tetracycline | 1550 | 1105 | 0.952 | 0.812 |
| chloramphenicol | 1326 | 752 | 0.920 | 0.694 |
| amoxicillin | 1241 | 767 | 0.928 | 0.717 |
| trimethoprim | 1225 | 540 | 0.857 | 0.538 |
| ertapenem | 1098 | 234 | 0.723 | 0.378 |
| ceftriaxone | 1051 | 499 | 0.918 | 0.745 |
| cefazolin | 987 | 827 | 0.951 | 0.867 |
| streptomycin | 973 | 736 | 0.919 | 0.796 |
| levofloxacin | 950 | 768 | 0.910 | 0.866 |
| ampicillin/sulbactam | 725 | 507 | 0.874 | 0.777 |
| kanamycin | 600 | 477 | 0.914 | 0.846 |
| doxycycline | 556 | 440 | 0.935 | 0.815 |
| cefotaxime/clavulanic acid | 540 | 295 | 0.614 | 0.511 |
| ceftazidime/clavulanic acid | 539 | 136 | 0.468 | 0.318 |
| cephalothin | 441 | 302 | 0.964 | 0.893 |
| sulfamethoxazole | 388 | 199 | 0.828 | 0.595 |
| amoxycillin/clavulanic acid | 345 | 185 | 0.601 | 0.553 |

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
| persistent | 3277 | 0.99 | Core housekeeping genes, stable backbone |
| shell | 6082 | 0.49 | Intermediate frequency, environmental adaptation |
| cloud | 12960 | 0.09 | Rare genes, mostly recent acquisitions |

### Table S5 Complete results of the real-read spike-in samples

| Sample | True abundance | Estimated abundance | Detected | Graph nodes | Linear nodes | Correct |
|---|---|---|---|---|---|---|
| mix_1000000 | 0.4969 | 0.4908 | Yes | 5698 | 3713 | 6/6 |
| mix_200000 | 0.1649 | 0.1636 | Yes | 5603 | 3704 | 6/6 |
| mix_50000 | 0.0471 | 0.0480 | Yes | 5310 | 3626 | 6/6 |
| mix_10000 | 0.0098 | 0.0113 | Yes | 4064 | 2890 | 3/6 |
| mix_3000 | 0.0030 | 0.0048 | Yes | 2599 | 1853 | 2/6 |
| mix_0 | 0 | 0.0018 | No | 1254 | 880 | n/a |

### Table S6 Complete node-level comparison of DLE and COA attribution

DLE has high precision and conservative recall; COA has high recall with reduced precision at intermediate and high abundance. The two converge in pure culture and at very low abundance, with differences concentrated in the 1%–50% abundance range.

| Sample (true abundance) | DLE precision | DLE recall | DLE F1 | COA precision | COA recall | COA F1 |
|---|---|---|---|---|---|---|
| ecoli_1 (1.0) | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| ecoli_0.5 (0.5) | 0.985 | 0.746 | 0.849 | 0.904 | 0.991 | 0.946 |
| ecoli_0.1 (0.1) | 0.989 | 0.528 | 0.688 | 0.903 | 0.981 | 0.941 |
| ecoli_0.05 (0.05) | 0.988 | 0.520 | 0.681 | 0.901 | 0.973 | 0.936 |
| ecoli_0.01 (0.01) | 0.988 | 0.475 | 0.642 | 0.983 | 0.610 | 0.753 |
| ecoli_0.001 (0.001) | 0.977 | 0.226 | 0.367 | 0.969 | 0.296 | 0.454 |
| ecoli_0 (0) | 0.543 | 0.007 | 0.014 | 0.726 | 0.026 | 0.050 |

After feeding the same standard model with depth normalisation, DLE gives 29/30 correct phenotypes and COA 28/30; the node-F1 advantage does not translate into a phenotype advantage.

### Table S7 Positioning of related methods from the last five years relative to PanPath (all verified)

Only methods with verified authors and sources are included, grouped by pipeline, with numbers corresponding to the main-text references.

| Method (ref.) | Source | Core idea | Endpoint task | Key difference from PanPath |
|---|---|---|---|---|
| PanTax [25] | Genome Res 2026;36:405 | Pangenome graph + linear optimisation for strain-level abundance | Species classification and quantification | No resistance phenotype; PanPath reaches antibiotic-level phenotype |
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

Nested five-fold cross-validation fits the calibrator without leakage, and discrimination (AUROC/AUPRC) is unchanged before and after calibration; only the probability scale is corrected.

| View | Method | ECE | Brier |
|---|---|---|---|
| Graph | Uncalibrated | 0.0667 | 0.0895 |
| Graph | Platt | 0.0123 | 0.0802 |
| Graph | Isotonic | 0.0154 | 0.0807 |
| Linear | Uncalibrated | 0.1293 | 0.1721 |
| Linear | Platt | 0.0369 | 0.1339 |
| Linear | Isotonic | 0.0552 | 0.1374 |

Platt scaling reduces the pooled graph ECE from 0.0667 to 0.0123 and Brier from 0.0895 to 0.0802, so calibrated probabilities can be used directly for confidence expression in clinical reports.

### Table S9 Detection limit and phenotype accuracy on dense abundance gradients

At one million total reads, most gradients from 0.8% abundance give 6/6 phenotypes, with 5/6 arising from single-point random-downsampling fluctuation.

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

Anchoring time grows nearly linearly with read count, and node count is near saturation at 100k reads; as a control, the MMseqs all-versus-all scheme at the same scale takes 553.7 seconds. Node-representative plus minimap2 handles clinical samples in real time on an ordinary workstation.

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

**C. Phenotype loss function (full cohort)**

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

Performance falls nearly linearly with noise, and at 30% label flipping AUROC remains above chance, so the model tolerates the mislabelling present in real databases to some degree.

### Table S14 EUCAST v15.0 MIC breakpoint table and complete agar-dilution results

**A. Breakpoint table (Enterobacterales, mg/L)**

| Liverpool antibiotic | Corresponding internal column | S ≤ | R > |
|---|---|---|---|
| amoxicillin | amoxicillin | 8 | 8 |
| amoxicillin_clavulanic_acid | amoxycillin_clavulanic_acid | 8 | 8 |
| cefepime | cefepime | 1 | 4 |
| ceftazidime | ceftazidime | 1 | 4 |
| chloramphenicol | chloramphenicol | 8 | 8 |
| ciprofloxacin | ciprofloxacin | 0.25 | 0.5 |
| gentamicin | gentamicin | 2 | 2 |
| meropenem | meropenem | 2 | 8 |

**B. Label-conversion counts**

| Antibiotic | Total n | S | R | ATU removed | Resistance rate |
|---|---|---|---|---|---|
| amoxicillin | 544 | 66 | 478 | 0 | 0.879 |
| amoxicillin_clavulanic_acid | 450 | 59 | 391 | 0 | 0.869 |
| cefepime | 722 | 473 | 205 | 44 | 0.302 |
| ceftazidime | 721 | 440 | 212 | 69 | 0.325 |
| chloramphenicol | 709 | 656 | 53 | 0 | 0.075 |
| ciprofloxacin | 703 | 430 | 266 | 7 | 0.382 |
| gentamicin | 532 | 355 | 177 | 0 | 0.333 |
| meropenem | 711 | 687 | 14 | 10 | 0.020 |

**C. External validation on MIC-converted labels (graph versus linear)**

| Antibiotic | Graph AUROC | Graph AUPRC | Graph balAcc | Linear AUROC | Linear AUPRC | Linear balAcc |
|---|---|---|---|---|---|---|
| amoxicillin | 0.805 | 0.963 | 0.768 | 0.615 | 0.919 | 0.549 |
| amoxycillin_clavulanic_acid | 0.679 | 0.925 | 0.595 | 0.360 | 0.824 | 0.373 |
| cefepime | 0.887 | 0.791 | 0.746 | 0.783 | 0.566 | 0.720 |
| ceftazidime | 0.920 | 0.864 | 0.856 | 0.813 | 0.639 | 0.745 |
| chloramphenicol | 0.749 | 0.297 | 0.700 | 0.686 | 0.155 | 0.667 |
| ciprofloxacin | 0.935 | 0.926 | 0.877 | 0.924 | 0.896 | 0.866 |
| gentamicin | 0.876 | 0.829 | 0.801 | 0.712 | 0.461 | 0.656 |
| meropenem | 0.866 | 0.487 | 0.774 | 0.743 | 0.122 | 0.641 |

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

The values in Tables S15–S17 come from the original papers, with datasets, splits, labels and metrics all differing, so they cannot be compared directly with the harmonised measurements in main-text Tables 6–8; they serve only to locate the PanPath components within the method landscape.

### Table S18 Flat-library verification and complete external ST stratification

Element-wise verification of the flat multi-reference library and graph presence: 9,412 isolates × 22,319 nodes = 210,066,428 cells, with zero differences.

External ST stratification of the 762 isolates (summary across eight disk antibiotics):

| Stratum | View | n | Mean AUROC | Mean AUPRC | Balanced accuracy |
|---|---|---|---|---|---|
| Novel ST | Graph | 292 | 0.785 | 0.774 | 0.704 |
| Novel ST | Linear | 292 | 0.568 | 0.635 | 0.553 |
| Shared ST | Graph | 5,143 | 0.835 | 0.763 | 0.766 |
| Shared ST | Linear | 5,143 | 0.640 | 0.517 | 0.628 |
| ST unknown | Graph | 176 | 0.821 | 0.738 | 0.758 |
| ST unknown | Linear | 176 | 0.676 | 0.614 | 0.655 |

ST overlap: the training set has 915 STs, with 110 overlapping externally; 696/736 external isolates with a known ST (94.6%) are shared ST, 40 are novel ST and 26 have unknown ST.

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

| Antibiotic | n | Graph AUPRC | Linear AUPRC | Graph F1 | Linear F1 |
|---|---|---|---|---|---|
| ciprofloxacin | 255 | 0.913 | 0.721 | 0.881 | 0.734 |
| gentamicin | 236 | 0.774 | 0.600 | 0.615 | 0.477 |
| meropenem | 242 | 0.862 | 0.671 | 0.684 | 0.370 |
| cefepime | 245 | 0.884 | 0.560 | 0.848 | 0.584 |
| ceftazidime | 124 | 0.922 | 0.500 | 0.912 | 0.651 |
| amikacin | 256 | 0.910 | 0.802 | 0.710 | 0.614 |
| trimethoprim/sulfamethoxazole | 221 | 0.903 | 0.593 | 0.854 | 0.608 |
| ertapenem | 199 | 0.809 | 0.692 | 0.625 | 0.443 |
| piperacillin/tazobactam | 227 | 0.827 | 0.661 | 0.776 | 0.672 |
| levofloxacin | 205 | 0.820 | 0.816 | 0.740 | 0.764 |

The graph wins AUPRC 10/10, with a mean gain of +0.212; the KP cohort contains 106 distinct STs and 22 isolates with unknown ST, and grouped CV is partitioned by ST.

### Table S21 Complete bootstrap confidence intervals and BH correction for all 33 antibiotics

| Antibiotic | n | Graph AUPRC | Linear AUPRC | Difference 95% CI | BH q |
|---|---|---|---|---|---|
| ciprofloxacin | 7966 | 0.862 | 0.726 | [0.118, 0.154] | 1.82e-73 |
| gentamicin | 7934 | 0.839 | 0.331 | [0.483, 0.535] | 0.00e+00 |
| ceftazidime | 7633 | 0.769 | 0.386 | [0.349, 0.410] | 5.35e-305 |
| cefotaxime | 7269 | 0.879 | 0.497 | [0.357, 0.406] | 2.48e-120 |
| ampicillin | 7177 | 0.957 | 0.781 | [0.163, 0.189] | 1.54e-03 |
| meropenem | 6471 | 0.236 | 0.057 | [0.102, 0.254] | 0.00e+00 |
| piperacillin/tazobactam | 6406 | 0.484 | 0.163 | [0.272, 0.366] | 0.00e+00 |
| trimethoprim/sulfamethoxazole | 4741 | 0.889 | 0.617 | [0.249, 0.294] | 1.48e-09 |
| cefuroxime | 4678 | 0.631 | 0.320 | [0.272, 0.348] | 3.89e-132 |
| amoxicillin/clavulanic acid | 4406 | 0.671 | 0.435 | [0.208, 0.263] | 2.49e-110 |
| imipenem | 2307 | 0.708 | 0.283 | [0.355, 0.500] | 1.94e-91 |
| nalidixic acid | 1769 | 0.895 | 0.726 | [0.141, 0.199] | 2.95e-02 |
| aztreonam | 1756 | 0.776 | 0.600 | [0.137, 0.214] | 3.43e-02 |
| cefepime | 1742 | 0.670 | 0.464 | [0.159, 0.245] | 9.83e-18 |
| cefoxitin | 1720 | 0.786 | 0.471 | [0.270, 0.356] | 2.47e-22 |
| tobramycin | 1666 | 0.759 | 0.393 | [0.316, 0.415] | 6.27e-36 |
| tetracycline | 1550 | 0.953 | 0.812 | [0.112, 0.167] | 2.25e-25 |
| chloramphenicol | 1326 | 0.920 | 0.694 | [0.195, 0.258] | 1.45e-05 |
| amoxicillin | 1241 | 0.928 | 0.717 | [0.179, 0.241] | 3.47e-08 |
| trimethoprim | 1225 | 0.856 | 0.538 | [0.277, 0.355] | 4.22e-01 |
| ertapenem | 1098 | 0.723 | 0.377 | [0.272, 0.410] | 2.47e-27 |
| ceftriaxone | 1051 | 0.918 | 0.745 | [0.136, 0.206] | 3.08e-01 |
| cefazolin | 987 | 0.951 | 0.867 | [0.055, 0.113] | 1.83e-50 |
| streptomycin | 973 | 0.919 | 0.796 | [0.093, 0.152] | 3.24e-23 |
| levofloxacin | 959 | 0.910 | 0.866 | [0.019, 0.067] | 1.19e-02 |
| ampicillin/sulbactam | 725 | 0.875 | 0.776 | [0.065, 0.135] | 2.69e-02 |
| kanamycin | 600 | 0.914 | 0.846 | [0.035, 0.101] | 2.09e-13 |
| doxycycline | 556 | 0.935 | 0.815 | [0.079, 0.156] | 3.24e-15 |
| cefotaxime/clavulanic acid | 540 | 0.614 | 0.511 | [0.053, 0.146] | 4.41e-01 |
| ceftazidime/clavulanic acid | 539 | 0.468 | 0.318 | [0.080, 0.214] | 4.13e-05 |
| cephalothin | 441 | 0.964 | 0.893 | [0.049, 0.100] | 6.80e-04 |
| sulfamethoxazole | 388 | 0.828 | 0.595 | [0.169, 0.290] | 1.03e-01 |
| amoxycillin_clavulanic_acid | 345 | 0.600 | 0.554 | [-0.022, 0.109] | 1.08e-03 |

For 32/33 antibiotics the lower CI bound of the difference is above zero; only amoxycillin_clavulanic_acid spans zero. After BH correction 29/33 retain q < 0.05. Bootstrap: 800 resamples, seed 20261220.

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

After shuffling, AUROC falls everywhere to 0.415–0.562 (chance level 0.5), and shuffled AUPRC converges to the positive rate (e.g. ampicillin 0.637 ≈ 0.619, tetracycline 0.764 ≈ 0.724). Three shuffles per antibiotic are averaged; subset seed 77, LR uses liblinear with sparse CSR. The linear view likewise returns to chance (e.g. shuffled ciprofloxacin AUROC 0.461).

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

---

## Supplementary Methods

### Anchoring parameters

All minimap2 short-read anchoring uniformly uses `-N 30 --secondary=yes`, retaining multiple candidates and taking the best match per read; the node-representative index is built with `-k15 -w10`. Nanopore long-read anchoring uses `-x map-ont`. The linear control uses the same engine and parameters, with the reference sequence as the only difference.

### Fixed graph filter

The gain decomposition uses a precomputed symmetrically normalised adjacency matrix:

\[
\hat A = D^{-1/2}(A+I)D^{-1/2}
\]

One- and two-hop smoothing take \(\hat A X\) and \(\hat A^2 X\) respectively. The filter contains no learnable parameters and introduces adjacency topology alone, followed by the same linear probe, ensuring that the comparison changes only topology.

### Label cleaning

Acquired-resistance labels retain only CARD protein-homology models, requiring identity ≥ 0.9, query coverage ≥ 0.9 and target coverage ≥ 0.8, aggregated by specific AMR gene family and excluding core superfamilies appearing in more than half of the genomes. After cleaning, 33 acquired-resistance families and 91 accessory virulence factors remain, each positive label traceable to a specific ARO or VFG entry.

### Calibration protocol

Probability calibration uses nested five-fold folds: outer folds hold out test samples, and inner folds fit Platt (sigmoid) or isotonic calibrators on the training set before applying them to the outer test. Calibrators never touch the samples they calibrate, avoiding calibration leakage.

### Computing environment

Graph construction and anchoring run in the WSL Ubuntu conda environment panpath-graph, containing minigraph, PPanGGOLiN, MMseqs2, minimap2 and seqkit; model training runs in the panpath-ml environment, containing PyTorch, scikit-learn, SciPy and Matplotlib, on a 24 GB GPU.





