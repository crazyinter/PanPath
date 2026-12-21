# PanPath: redrawing the reference coordinates for clinical antimicrobial resistance surveillance with a pangenome graph

> Target organism: *Escherichia coli*
> Article type: methodological research article (main text)
> Main-text display items: Figures 1–8 and Tables 1–13; supplementary material is given in *PanPath Supplementary Information* (Figures S1–S8, Tables S1–S23); references are numbered [1]–[43].

---

## Abstract

A reference genome is the coordinate system on which sequencing reads are interpreted, and the reach of those coordinates sets the limit of what can be read from a sample. For more than two decades this system has been anchored to a single strain. In an open-pangenome organism such as *E. coli*, much of the accessory gene repertoire that determines resistance—among more than twenty thousand genes at the species level—lies outside that single reference. As clinical susceptibility decisions move toward sequencing, these genes are either discarded during alignment or misassigned to a paralogous locus, and the error propagates to the predicted phenotype; in a mixed, multi-species metagenome, reads from close relatives landing on shared genes compound the problem.

Here we present PanPath, which replaces the linear reference with a pangenome graph and integrates graph construction, intelligent gene annotation, read anchoring and resistance inference into one pipeline that shares a single set of node coordinates. To keep a large graph rapidly searchable, PanPath retains one representative sequence per gene family and builds a lightweight 19 MB minimap2 index, giving sub-second anchoring for an individual isolate while raising accessory-genome coverage from 84% for the linear reference to over 99%. Across the full cohort of 9,412 isolates and 33 antibiotics, under sequence-type-grouped cross-validation, the graph coordinates attain a mean AUROC of 0.845 and AUPRC of 0.791, compared with 0.681 and 0.575 for the linear reference; for 32 of 33 antibiotics the lower bound of the bootstrapped 95% confidence interval of the AUPRC difference is above zero, and 29 retain q < 0.05 after Benjamini–Hochberg correction. Decomposing the gain, we find that it arises almost entirely from more complete reference coverage rather than from graph message passing—a conclusion mirrored in single-gene annotation, where a protein language model dominates and additional graph propagation adds nothing. For quinolone resistance, which is driven by point mutations, PanPath adds base-level mutation evidence through mechanism-first fusion, reaching an AUROC of 0.984 for ciprofloxacin, with resistance rising monotonically with the number of mutated sites. In genuine mixed communities, a dual-layer evidence framework separates community-level resistance detection from target-species attribution, and every sample at or above 4.7% abundance in real sequencing reads is classified correctly (18/18). On a fully independent 762-isolate clinical cohort from the United Kingdom, the graph wins all eight directly interpreted antibiotics, with external performance matching internal cross-validation; antibiotics available only as MICs yield directionally consistent secondary results after EUCAST breakpoint conversion. PanPath provides a reproducible method, a numerical benchmark and an explicit map of its capability boundaries for moving pangenome graphs into routine resistance surveillance.

---

## Introduction

Modern genomics rests on a deceptively simple premise: a reference sequence exists, reads from every new sample are aligned to it, and variants, genes and phenotypes are then discussed within those coordinates. For a long time that reference came from a single individual. The human reference genome has been the backbone of the field since its draft appeared more than twenty years ago, yet it is fundamentally a haploid mosaic, and any sequence beyond it is unobservable—a systematic blind spot known as the streetlamp effect, in which one can see only what the lamp illuminates.

The life sciences are now collectively replacing these coordinates. The Telomere-to-Telomere consortium first closed the gaps within a single genome, and the Human Pangenome Reference Consortium followed in 2023 with the first draft pangenome, integrating 47 genetically diverse diploid assemblies into a single graph, adding 119 million base pairs relative to the old reference, reducing short-read small-variant discovery errors by 34% and increasing structural-variant detection by 104%, with a target of 350 individuals and 700 haplotypes [43]. The unit of reference has thereby shifted from a representative individual to the complete genetic space of a species.

In microbiology this shift is not an enhancement but a necessity. Bacteria commonly carry open pangenomes, in which the total gene count of a species keeps growing as new isolates are added, and no single strain can represent it. The model strain MG1655 encodes only about 4,300 genes, whereas *E. coli* at the species level holds more than twenty thousand. The surplus is dominated by accessory genes borne on plasmids, genomic islands and prophages, governing resistance, virulence and environmental adaptation—precisely the part that matters most in the clinic. To fix the coordinates of an entire species to one model strain is to place the genes the clinic needs most beyond the light in advance.

The limitation of reference coordinates has become urgent because it collides with the global crisis of antimicrobial resistance. The World Health Organization ranks resistance among the ten leading public-health threats to humanity. A systematic analysis drawing on data from 204 countries and territories estimated that in 2019 roughly 1.27 million people died directly from bacterial resistance and 4.95 million deaths were associated with it, a toll exceeding that of HIV/AIDS or malaria in the same year; *E. coli* ranked first among the six leading resistant pathogens, with both third-generation-cephalosporin-resistant and fluoroquinolone-resistant *E. coli* among the high-burden pathogen–drug combinations [42].

Clinical susceptibility decisions are moving from culture-based testing toward faster sequencing, and the logic of sequence-based resistance appears straightforward: align reads to a reference, locate the resistance determinants and report a phenotype. But the entire reliability of that logic rests on the reference coordinates. When reads from a new sample are aligned to MG1655, genes absent from the reference meet one of two fates: they are lost outright, or they are forced onto a paralogous locus. The error amplifies along a chain from incomplete gene coverage through a distorted functional profile to an incorrect phenotype, and because it originates in the reference structure itself it cannot be tuned away. For sequencing to genuinely underpin clinical resistance surveillance, the reference must first be able to represent the whole species.

A pangenome graph is the more suitable form of coordinate. It integrates variation from many strains into one graph: conserved regions form a shared backbone, variable regions form alternative paths, and accessory genes are retained in full as graph nodes rather than discarded as reference-extraneous. Recent tools allow such structures to be built at scale: minigraph efficiently produces a base-level sequence-variation graph [1], while PPanGGOLiN combines MMseqs2 clustering with a gene-adjacency graph and partitions genes into persistent, shell and cloud groups by frequency [2,3]; the variation-graph toolkit vg lets reads map directly onto graph coordinates [11] and has supported structural-variant genotyping across thousands of genomes [12], and the representation and properties of pangenome graphs have been reviewed systematically [13].

Graph coordinates solve the problem of capacity, but nodes without functional labels cannot be used clinically, and who is to annotate the tens of thousands of nodes on a graph remains a gap. The three existing annotation routes each have blind spots. Sequence-homology methods such as BLAST [24] and HMMER fail for distant homologues and novel lineages; the protein language model ESM-2 treats each protein as an isolated sequence and does not use its position in the genome or its population-level co-occurrence [4]; and existing graph-neural-network annotators such as GAT-GO and PPA-GCN are built on protein residue graphs or collinearity networks rather than directly on a sequence pangenome graph. The multi-genome aligner Progressive Cactus can already establish cross-species homology coordinates at larger scales [14], yet graph-based learning for within-species gene annotation remains open. Functionally related genes are clustered as operons, gene clusters and genomic islands, and this neighbourhood is explicitly encoded by graph topology but has not been systematically exploited by learning-based annotators. Fusing sequence representations with graph structure is the natural direction, but how much the structure actually contributes once fused is a question for experiment rather than assumption.

Taking a pangenome graph into the clinic adds obstacles absent from single-isolate work. A real faecal or gut sample is a mixture of species, in which the target *E. coli* often makes up only a small fraction, and reads from closely related Enterobacteriaceae anchor to shared nodes, crediting paralogous species' signals to the target and producing false positives. Nor is resistance determined solely by gene presence: point mutations, dosage and regulation matter, and quinolone resistance driven largely by gyrA/parC target-site mutations is missed by presence alone. Low abundance means that the limit of detection must be calibrated under real sequencing conditions rather than reported only on ideal isolates. A clinically usable framework must therefore answer at once whether the target species is present, how abundant it is and what its phenotype is, while remaining honest where evidence is insufficient.

We introduce PanPath, which connects graph construction, annotation and clinical inference on a unified pangenome-graph representation and tests the true contribution at each stage with a single, consistent measurement protocol rather than assuming that greater complexity is always better. The principal contributions and findings are as follows. First, we build a dual-scale, coordinate-alignable pangenome graph in which a sequence graph captures base-level variation and a gene graph captures family adjacency together with core/accessory partitions. Second, we design multimodal node encoding and relational path-aware graph attention, and in practice diagnose a low-frequency bias in co-occurrence relations and provide a robust correction. Third, representative gene-family sequences combined with minimap2 form a lightweight anchoring index that delivers sub-second, high-fidelity read anchoring [5]. Fourth, we add base-level point-mutation evidence through mechanism-first fusion, bringing the causal mechanism of quinolone resistance into the inference and quantifying the dosage effect of mutations. Fifth, a dual-layer evidence framework handles complex communities by separating community-level functional detection from target-species attribution, establishing a reliable operating line on real reads. Sixth, we validate generalisation on an independent external clinical cohort and distinguish directly interpreted labels from MIC breakpoint-converted labels.

---

## Results

### A pangenome graph markedly increases read coverage

On seven evenly spaced holdout genomes, the same reads were anchored to the graph and linear references separately. Overall node coverage was 99.48% for the graph and 84.37% for the linear reference, with the same direction across all seven genomes (Fig. 2). The structure of the gain is clear: the two are nearly tied in the persistent core (100% versus 99.43%), the linear reference loses on average 53% of the shell while the graph captures it all, and the linear reference loses almost the entire cloud (0.12%) whereas the graph still recovers 74.08%. The increment from the pangenome graph is concentrated in the accessory genome, precisely the structural blind spot of a linear reference.

![Figure 2 Node coverage of the graph versus the linear reference on holdout genomes](../data/05_results/figures/wp3_coverage.png)

On a real AST cohort of 460 isolates, the graph reaches 18,445 distinct nodes, or 82.6% of the full graph, while the linear reference reaches only 4,106 nodes, or 18.4%; the gene space visible to the graph is 4.5 times larger.

### Coverage gains translate into phenotype gains

The coverage difference carries through to phenotype. On the seven holdout genomes, the graph reaches a phenotype recall of 1.000 and F1 of 0.787, whereas the linear reference attains a recall of only 0.045 and F1 of 0.077. In total 43 functional classes are recovered by the graph alone and lost completely from the linear reference, including CTX-M beta-lactamases, APH aminoglycoside kinases, Shiga toxins, type III secretion systems and effectors, the K1 capsule, fimbriae and siderophores. The additional accessory genes captured translate directly into more complete and more accurate functional and phenotype judgments.

### The graph wins all 33 antibiotics in the full cohort

We ran sequence-type-grouped cross-validation on the full cohort of 9,412 isolates and 33 antibiotics; the aggregate results are given in Table 1 and Fig. 3.

**Table 1. Grouped cross-validation summary of the pangenome graph and linear reference on the full cohort**

| View | Mean AUROC | Mean AUPRC | Antibiotics won |
|---|---|---|---|
| Pangenome graph | 0.845 | 0.791 | 33 |
| Linear MG1655 | 0.681 | 0.575 | 0 |

![Figure 3 Grouped cross-validation AUPRC across all 33 antibiotics; the graph wins every comparison](../data/05_results/figures/wp4_33antibiotics.png)

The mean paired AUPRC difference is +0.216, with the graph winning all 33 antibiotics without exception. The advantage persists even on rare labels with very few resistant isolates: for meropenem, with only 100 resistant isolates, the graph AUPRC is 0.236 against 0.058 for the linear reference, an approximately fourfold difference; for imipenem the values are 0.709 versus 0.282. The largest AUPRC advantages occur for gentamicin, trimethoprim/sulfamethoxazole and ceftazidime, whose resistance is driven by acquired accessory genes.

### The advantage is statistically robust

We applied the Wilcoxon signed-rank test to the paired results across 33 antibiotics. On both AUPRC and AUROC the graph wins all 33 of 33 comparisons, with a test statistic W = 0 and a two-sided p = 2.33 × 10⁻¹⁰, the smallest p attainable for this test at n = 33 (2/2³³), and a rank-biserial correlation r = 1.0. The mean AUPRC difference is +0.216, with a 10,000-bootstrap 95% confidence interval of [0.177, 0.256] and a standardised effect size Cohen's d_z = 1.81; the mean AUROC difference is +0.163 with d_z = 2.63. On F1 the graph wins 32 of 33 antibiotics (p = 4.66 × 10⁻¹⁰).

Per-antibiotic paired bootstrap (800 resamples) gives a finer account: for 32 of 33 antibiotics the lower bound of the 95% confidence interval of the AUPRC difference is above zero, and only one spans zero. After Benjamini–Hochberg correction of the 33 raw p values, 29 antibiotics retain q < 0.05, with the largest q equal to 0.441. The paired tests for all eight mechanism-class aggregates are positive, with AUPRC gains ranging from +0.116 to +0.282. The few antibiotics that are not significant after correction cluster in categories with small samples or extreme positive rates, and this is reported as it stands; the main body of evidence is consistent across direction, effect size and multiple-testing correction, so the graph's advantage is not sampling fluctuation.

### Decomposing the gain: coverage dominates while topology adds nothing

A pangenome graph changes both the set of genes covered and the connection topology between nodes, and we separated the two contributions. On 2,000 isolates and eight representative antibiotics, the same linear probe was fitted to four inputs: linear-reference presence, direct graph-node presence, graph presence smoothed by a one-hop fixed graph filter, and two-hop smoothing. The fixed filter uses a symmetrically normalised adjacency matrix with self-loops, introducing adjacency topology alone without new learnable parameters.

**Table 2. Decomposition of the graph gain (mean AUPRC across eight antibiotics)**

| Input | Mean AUPRC | Increment over previous step |
|---|---|---|
| Linear presence | 0.455 | — |
| Direct graph-node presence | 0.716 | Coverage +0.262 |
| Graph + one-hop topological smoothing | 0.708 | Topology −0.009 |
| Graph + two-hop topological smoothing | 0.701 | Topology −0.016 |

The gain of the graph comes almost entirely from coverage: expanding the reference from a single MG1655 strain to 22,319 families raises AUPRC by 0.262. Layering adjacency topology on top produces slight negative increments for both one- and two-hop smoothing, with no positive contribution. Once node presence already characterises which resistance determinants an isolate carries, averaging neighbour information against one another only blurs the signal slightly, and adjacency topology supplies no additional discriminative information.

This result explains why a simple logistic regression is already sufficient for the phenotype task, with no need for a complex online GNN, and it agrees with the observation that on node-level single-gene annotation ESM dominates and graph message passing adds nothing. The value of the graph is first to provide a more complete gene space as a reference structure, rather than to improve phenotype prediction through message passing itself.

### Base-level mutations and mechanism-first fusion

Genome-wide mutation extraction completed in 429 seconds, and the association between mutations and ciprofloxacin phenotype is clear: the frequency of gyrA position 83 is 0.933 in resistant isolates and 0.109 in susceptible ones, and for parC position 80 the values are 0.896 versus 0.026. The classical rule that any gyrA mutation confers resistance already reaches an accuracy of 0.909.

On the 7,966 isolates with ciprofloxacin labels, the sequence-type-grouped comparison of the three evidence types is given in Table 3 and Fig. 4.

**Table 3. Comparison of three evidence types on the full ciprofloxacin cohort**

| Feature | AUROC | AUPRC | F1 |
|---|---|---|---|
| Graph presence | 0.926 | 0.861 | 0.787 |
| Base-level mutations alone | 0.965 | 0.954 | 0.945 |
| Mechanism-first fusion | **0.984** | **0.970** | 0.936 |

![Figure 4 Performance of the three ciprofloxacin evidence types; mechanism-first fusion is best](../data/05_results/figures/wp5_full_fusion.png)

Point mutations are causal evidence that transfers across clonal types and, used alone, already outperform gene presence markedly. Naively concatenating high-dimensional presence dilutes the mutation signal, whereas mechanism-first fusion raises AUROC to 0.984 and AUPRC to 0.970, exceeding both constituent evidence types. Graph and mutation evidence are complementary rather than redundant.

### A dosage effect of cooperating mutations

Quinolone resistance follows a model of progressively accumulating target-site mutations, and we quantified it both by mutation combination and by the number of mutated sites. Taking the reference protein as the wild type across 7,966 isolates, the resistance rate is only 1.95% in the no-mutation group, rises to 18.89% with a gyrA mutation alone, and reaches 97.44% when gyrA and parC are mutated together, with the three groups differing strongly (chi-square = 6,864, p < 10⁻³⁰⁰).

**Table 4. Dosage relationship of ciprofloxacin resistance with the number of mutated sites**

| Number of mutated sites | Isolates | Resistance rate |
|---|---|---|
| 0 | 5,190 | 0.019 |
| 1 | 497 | 0.189 |
| 2 | 70 | 0.657 |
| 3 | 1,431 | 0.978 |
| 4 | 778 | 0.990 |

Resistance rises monotonically from 1.95% to 98.97% with the number of sites, and the Spearman correlation between site count and resistance is rho = 0.888. A single gyrA mutation confers only partial resistance, and near-complete resistance requires a second site such as parC; this is the molecular basis for combination therapy in the clinic and for the fact that single-mutation isolates may still be inhibited by high-dose drugs. The mechanism-first model encodes this dosage structure explicitly rather than learning a binary switch.

### Detection, quantification and attribution in complex communities

The unfiltered baseline exposes the central tension in complex communities: negative samples containing no *E. coli* still hit 2,425 graph nodes, of which 597 are pure-background false positives, while samples containing *E. coli* consistently produce about 590 false-positive nodes, mostly from five closely related Enterobacteriaceae.

Nodes are divided by background interpretability into 19,040 specific nodes and 3,279 taxonomically ambiguous nodes (Fig. S1). Of the 5,535 true nodes hit in pure culture, 3,023 are specific and 2,512 are shared; simply blacklisting shared nodes would sacrifice 45% of true nodes, so soft attribution is used.

On controlled mock communities, the read fraction on specific nodes is almost perfectly linear with true abundance (Fig. S2), and after calibration the abundance error at every gradient is no more than 0.0007, with negative background noise of only 0.05%. High-confidence attribution reaches a precision of 0.98, and false-positive nodes fall from about 590 to 30–63 (Fig. S3), while after depth normalisation phenotype accuracy is 29/30 (Fig. S4).

### The precision–recall trade-off of constraint-optimized attribution

COA and DLE show opposite attribution characteristics on the same mock samples (Fig. 5; full metrics in Supplementary Table S6). DLE scores ambiguous nodes independently and keeps node precision above 0.98, but recall at intermediate and high abundance is only 0.52–0.75, a conservative strategy that misses some shared true nodes. COA uses the global abundance equation to spread the target-read budget across shared nodes, raising intermediate-to-high-abundance recall to 0.97–0.99 but lowering precision to 0.90 and introducing about 580 misattributed nodes per sample. The reason is that the local identity posterior cannot distinguish closely related shared nodes in the first place, and a large target budget sweeps background mis-anchors into the target.

The node-level F1 difference does not translate into a phenotype advantage. When the two attributions feed the same standard model with depth normalisation, DLE gives 29/30 correct phenotypes and COA 28/30; the extra misattributed nodes of COA pull the resistance probability for gentamicin, a weak-signal antibiotic, below threshold at 10% and 1% abundance, whereas DLE errs only once at 1%. Higher node recall does not mean more accurate phenotype, and misattribution's interference with weakly discriminating antibiotics offsets the recall gain. The precision-first DLE is the default attribution, with COA as a complementary option when high recall is needed and more candidates can be tolerated.

![Figure 5 DLE versus COA attribution: the precision–recall trade-off and behaviour on weak-signal antibiotics](../data/05_results/figures/wp8_coa_compare.png)

### Validation on real sequencing reads

For the real premature-infant faecal sample ERR10298189, the R1 set contains 1.01 million reads, of which only 1,584 (0.16%) anchor to the graph, hitting 1,254 nodes, with an estimated abundance of 0.184% below the detection limit. The framework judges reliable detection not to be reached and makes no species-level phenotype attribution; at the community layer only two marginal AMR nodes supported by single reads are detected.

To validate positive inference under real error, real sequencing reads from the target strain (not simulated) were spiked into that real community background. Across six gradients the abundance estimates agree closely with the true values with no systematic bias (Fig. S7). The phenotype results (Fig. 6) are 18/18 correct across the three gradients at or above 4.7% abundance, with a Clopper–Pearson 95% confidence interval of [0.815, 1.000]; ampicillin and meropenem (susceptible) are correct in every detected sample, and the negative sample is correctly marked as not detected. Across all attributable samples the score is 23/30, with interval [0.577, 0.901], and the errors concentrate at 1% abundance and below, where target coverage is insufficient.

Real data are more conservative than the wgsim mock at low abundance, the difference arising from real sequencing error, GC bias and a more complex background. The lowest observed gradient with all-correct results is 4.7%, and after rounding with a safety margin the practical operating line is set at 5% abundance: species-level phenotype attribution is given only above 5%, while below it only the community resistome is reported with a note that target-species evidence is insufficient. The 4.7% is the observed critical point and 5% the operational threshold derived from it.

![Figure 6 Abundance estimates and phenotype results of the real-read spike-in experiment](../data/05_results/figures/wp6_real_phenotype.png)

### Independent external cohort validation

*Primary analysis: disk-diffusion direct labels.* On the 762-isolate Liverpool clinical cohort, applying the model trained on the full BV-BRC data without further tuning, the graph wins all eight directly interpreted antibiotics against the linear reference (Fig. 7, Table 5). The graph attains a mean AUROC of 0.838, AUPRC of 0.772 and balanced accuracy of 0.767, against 0.640, 0.526 and 0.625 for the linear reference. External AUPRC is broadly comparable to internal cross-validation and higher for some antibiotics, so the model does not collapse on an independent cohort differing in geography, sampling period and testing laboratory, and the internal evaluation is not overfit.

**Table 5. Independent external cohort summary, separated by label source**

| Label source | View | Mean AUROC | Mean AUPRC | Balanced accuracy | Wins |
|---|---|---|---|---|---|
| Disk direct (primary, n=8) | Graph | 0.838 | 0.772 | 0.767 | 8/8 |
| Disk direct (primary, n=8) | Linear | 0.640 | 0.526 | 0.625 | 0/8 |
| MIC breakpoint-converted (secondary, n=8) | Graph | 0.840 | 0.760 | 0.765 | 8/8 |
| MIC breakpoint-converted (secondary, n=8) | Linear | 0.704 | 0.573 | 0.652 | 0/8 |

*Secondary analysis: MIC breakpoint-converted labels.* For the eight antibiotics available only as MICs, evaluated after conversion under EUCAST v15.0 breakpoints, the graph again wins all eight, with a mean AUROC of 0.840, AUPRC of 0.760 and balanced accuracy of 0.765, closely matching the disk primary values. This set depends on the chosen breakpoint version and is presented as independent secondary evidence, not pooled with direct labels.

The five newly covered antibiotics (amoxicillin, amoxicillin/clavulanic acid, cefepime, ceftazidime and chloramphenicol) extend external validation from 8 to 13 distinct antibiotics; ciprofloxacin, gentamicin and meropenem carry both disk and MIC external labels, and the two methods give directionally consistent judgments for them, providing a cross-check at the level of assay method.

![Figure 7 Independent external cohort: external graph-versus-linear AUPRC and the internal–external generalisation comparison](../data/05_results/figures/wp10_external_validation.png)

### The model learns genuine resistance mechanisms

Taking the 50 nodes with the largest regression coefficients for each antibiotic, known resistance nodes are enriched 30–68-fold, with correct mechanism matches: ampicillin has the highest TEM coefficient, ceftazidime is dominated by CTX-M, CMY and KPC, gentamicin maps to the AAC(3), APH and ANT aminoglycoside-modifying enzymes, and meropenem maps to the KPC and NDM carbapenemases. The model captures genuine resistance signals rather than spurious correlations.

### Robustness and detection boundaries

The core conclusions do not depend on a particular fold partition. On a random downsampled cohort of 2,000 isolates and eight representative antibiotics, five-fold grouped cross-validation with three random seeds gives 8/8 graph wins under every seed, with mean AUPRC of 0.699–0.716 and a between-seed standard deviation of only 0.0077; the linear reference over the same runs is 0.453–0.466, keeping the gap stable. Changing the partition moves the values by less than one percentage point while leaving direction and wins unchanged, so the graph's advantage is a stable property of the reference structure rather than an accident of one split.

Anchoring and attribution are insensitive to ordinary sequencing conditions. At a fixed 300,000 reads, across nine combinations of error rate 0.5%–2% and read length 100–250 bp, true-node coverage stays between 0.958 and 0.974, and false-positive nodes never exceed ten (Supplementary Table S11). Mean identity falls from 0.90 to 0.74 as error rises and reads shorten, but because node-representative anchoring takes only the best match per read, coverage and attribution are almost unaffected.

The physical essence of the detection limit is the effective read count of the target species rather than the abundance percentage. On denser gradients at one million total reads, most gradients from 0.8% abundance give 6/6 correct phenotypes, with occasional 5/6 arising from single-point binomial-downsampling fluctuation rather than systematic failure (Supplementary Table S9). Under ideal simulation about 1% abundance supports reliable inference; for real sequencing, with error, GC bias and a more complex background, the operating line is conservatively set at 5%, which corresponds to the read count needed for adequate effective target coverage.

![Figure 8 Robustness validation: multi-seed grouped CV, sequencing-condition sensitivity and detection-limit calibration](../data/05_results/figures/wp9_robust_validation.png)

### Three-pipeline numerical comparison against methods from the last five years

Rather than relying on qualitative description, we set up a harmonised head-to-head comparison on each of the three pipelines, with every method run on the same data, splits and metrics to give directly comparable numbers. Methods that could not be reproduced locally are cited from their original papers with the dataset and protocol labelled separately, not mixed into the harmonised measurements.

*Graph-construction pipeline (the same deterministic 50-isolate subset).* The family counts, partitions and resource costs of the four reference coordinates are given in Table 6.

**Table 6. Harmonised graph-construction measurements (50 *E. coli* isolates)**

| Method | Total families | Core/persistent | Soft core | Shell | Cloud | Time (s) | Peak memory (MB) |
|---|---|---|---|---|---|---|---|
| Linear MG1655 | 4,340 | — | — | — | — | — | — |
| Roary [30] | 20,594 | 2,642 | 478 | 3,288 | 14,186 | 1,694.4 | 1,276.2 |
| Panaroo [31] | 15,480 | 3,033 | 354 | 3,296 | 8,797 | 450.9 | 808.0 |
| PPanGGOLiN [2] | 13,338 | 3,428* | — | 2,882 | 7,028 | 84.0 | 1,104.2 |

\* PPanGGOLiN uses the persistent/shell/cloud three-part scheme; its persistent column corresponds to the core column of the other methods.

The difference in total family counts reflects clustering aggressiveness directly: Roary gives 20,594 families, 7,256 more than PPanGGOLiN, with twice as many cloud families, indicating that Roary splits many homologous genes into finer clusters. Panaroo and PPanGGOLiN are close in family count, with core/persistent sizes of 3,033–3,428 consistent with the accepted range of about 3,000 core genes in *E. coli*. In efficiency, PPanGGOLiN finishes in 84 seconds, 5.4 times faster than Panaroo and 20.2 times faster than Roary; peak memory for all three lies in the 0.8–1.3 GB range, with no order-of-magnitude difference.

*Annotation pipeline (the same 22,319 nodes, 15 labels and 60/20/20 split, three seeds).* Node-level multi-label metrics are given in Table 7.

**Table 7. Harmonised annotation measurements (test set, mean of three seeds)**

| Method | micro-F1 | macro-F1 | micro-AUPRC | macro-AUPRC |
|---|---|---|---|---|
| k-mer only | 0.545 | 0.326 | 0.582 | 0.376 |
| Fixed GCN | 0.796 | 0.602 | 0.892 | 0.749 |
| ESM-MLP | 0.807 | 0.604 | 0.896 | 0.753 |
| R-PGAT (full) | 0.565 | 0.230 | 0.660 | 0.427 |
| R-PGAT (co-occurrence removed) | 0.692 | 0.453 | 0.778 | 0.617 |

Pure k-mer composition is the weakest discriminator, with micro-F1 of only 0.545; adding ESM-2 brings ESM-MLP to 0.807 and micro-AUPRC 0.896, and the sequence prior of the protein language model forms the backbone of annotation performance. The fixed GCN (0.796) and ESM-MLP (0.807) are nearly tied, so standard graph propagation adds nothing. The full R-PGAT falls to 0.565 and recovers to 0.692 once co-occurrence is removed, the problem lying in the low-frequency bias of PPMI co-occurrence edges, consistent with the earlier diagnosis. These numbers make the conclusion clear: single-gene functional annotation is dominated by ESM, and graph propagation is unnecessary and, handled poorly, a source of noise.

*Clinical inference pipeline (full 9,412 isolates, 33 antibiotics, ST-grouped CV).* Mean values for learning and rule-based methods are given in Table 8.

**Table 8. Harmonised clinical inference measurements (mean across 33 antibiotics)**

| Method | Mean AUROC | Mean AUPRC | Mean F1 |
|---|---|---|---|
| Graph LR | **0.845** | **0.791** | 0.739 |
| Linear LR | 0.681 | 0.575 | 0.563 |
| Graph direct ARG hit | 0.631 | 0.534 | 0.564 |
| Linear direct ARG hit | 0.580 | 0.471 | 0.564 |

The rule-based method, which learns no weights and calls resistance only from hits to known AMR nodes, is the weakest, with AUPRC of only 0.534 and 0.471 under graph and linear views. It can find only determinants already annotated in the database and cannot use genes associated with resistance but not labelled in CARD, nor learn node–phenotype associations. The learning LR markedly outperforms the rule-based method, and graph LR exceeds linear LR by 0.216 AUPRC. The numerical ordering is consistent across all three pipelines: a more complete reference coordinate, learned weights and the protein-language-model prior are respectively the sources of performance, while complex graph propagation does not automatically confer gains.

Literature values for methods that could not be reproduced locally (PGAP2 [34], PanTA [33], ggCaller [32], PhiGnet [35], GAT-GO [36], KMA [41], RGI [7], Argo [26], DeepARG [39], HMD-ARG [38], FunGeneTyper [37] and Davies et al. [40]), with their datasets and protocols, are given in Supplementary Tables S15–S17.

### A flat multi-reference control and ST stratification

To separate reference-library size from graph topology completely, we explicitly built a flat multi-reference library: 22,319 representative gene-family sequences with no edges or paths. PanPath read anchoring already uses these representative sequences and the logistic regression uses no edges, so the graph view relies on topology at neither anchoring nor modelling. Element-wise verification across the full 9,412 isolates shows zero differences between flat-library and graph presence over 210,066,428 cells; the two are the same feature.

**Table 9. Full-cohort performance of the three reference coordinates (mean across 33 antibiotics)**

| Reference coordinate | Nodes | Mean AUROC | Mean AUPRC | Mean F1 |
|---|---|---|---|---|
| Linear MG1655 | 4,340 | 0.681 | 0.575 | 0.563 |
| Flat multi-reference (no topology) | 22,319 | 0.845 | 0.791 | 0.739 |
| Graph (22,319 nodes + topology) | 22,319 | 0.845 | 0.791 | 0.739 |

The flat library and graph perform identically, both 0.216 AUPRC above the single-strain linear reference. This anchors the conclusion: the performance gain comes from expanding the reference from one strain to 22,319 families spanning the whole species, and graph topology adds nothing on the presence-based phenotype task. The value of the graph must therefore be located beyond presence—namely in haplotype path constraints, region-level neighbour retrieval and the traceability of unified coordinates, three points taken up in the Discussion.

Whether the clonal background of the external cohort is independent determines what external validation can establish. We re-ran MLST on the 762 Liverpool isolates: 736 were assigned an ST and 26 were not. The training set contains 915 STs, of which 110 overlap with the external cohort. Among external isolates with a known ST, 696 (94.6%) have a clonal background seen in training, and only 40 belong to a novel ST absent from training.

**Table 10. External cohort performance stratified by ST (summary across eight disk antibiotics)**

| Stratum | View | n | Mean AUROC | Mean AUPRC | Balanced accuracy |
|---|---|---|---|---|---|
| Novel ST (unseen in training) | Graph | 292 | 0.785 | 0.774 | 0.704 |
| Novel ST | Linear | 292 | 0.568 | 0.635 | 0.553 |
| Shared ST (seen in training) | Graph | 5,143 | 0.835 | 0.763 | 0.766 |
| Shared ST | Linear | 5,143 | 0.640 | 0.517 | 0.628 |
| ST unknown | Graph | 176 | 0.821 | 0.738 | 0.758 |
| ST unknown | Linear | 176 | 0.676 | 0.614 | 0.655 |

On novel clones never seen in training the graph still reaches AUROC 0.785 and AUPRC 0.774, 0.217 AUROC above the linear reference, so the advantage is not memory of close clones. Graph performance on novel ST is 0.050 AUROC below shared ST, with clonal familiarity contributing a small gain while the core capability is retained. This stratification clarifies the evidence: the framework genuinely generalises to unseen clones, while the external cohort is dominated by shared-ST isolates, a composition reported as it stands rather than described loosely as entirely novel.

### End-to-end comparison with the assembly–annotation–RGI route

The conventional route for resistance analysis first assembles reads into contigs, then annotates genes and finally aligns against a resistance database with RGI. We benchmarked this route side by side with direct PanPath anchoring across six target-abundance gradients, with identical inputs.

**Table 11. Time and memory of the two routes (8 threads)**

| Target abundance | PanPath anchoring (s) | Assembly route total (s) | Speed-up | Assembly peak memory (GB) |
|---|---|---|---|---|
| 1.0 | 16.0 | 609.4 | 38.0 | 0.94 |
| 0.5 | 12.9 | 1,070.5 | 82.8 | 4.38 |
| 0.1 | 10.4 | 2,706.9 | 260.3 | 3.04 |
| 0.05 | 9.4 | 2,315.3 | 245.3 | 4.55 |
| 0.01 | 8.5 | 2,694.3 | 315.5 | 3.67 |
| 0.001 | 8.2 | 2,441.3 | 297.0 | 3.30 |

PanPath anchoring stays at 8–16 seconds across every gradient, while the assembly route takes 10–45 minutes, a 38–315-fold speed-up. The gap widens as abundance falls: low-abundance reads assemble into more fragmented contigs, and megahit and prokka take longer rather than less.

Beyond speed, we compared the retention of known AMR hits at full abundance. Using each route's hit set at abundance 1.0 as the reference, PanPath retains all source-strain AMR nodes at abundance 0.01 and above (retention 1.000), falling to 0.556 only at 0.001; assembly–RGI retention is already down to 0.696 at abundance 0.1 and 0.609 at 0.01. Direct anchoring is more robust at low abundance because it does not depend on assembly completeness—a single read hitting a node preserves evidence—whereas the assembly route loses genes that cannot be reconstructed when coverage is insufficient.

### Cross-species generalisation in a second species

To confirm that the framework is not effective only in *E. coli*, we independently reproduced the entire pipeline in *Klebsiella pneumoniae*: 355 isolates and ten mainstream antibiotics overlapping with *E. coli*, using the same PPanGGOLiN graph construction, node-representative anchoring and grouped-CV protocol. The graph view uses all 33,687 family nodes, while the linear control uses 4,243 persistent core nodes, matching the scale of a single-strain reference.

**Table 12. Grouped CV of graph versus linear in *K. pneumoniae* (mean across ten antibiotics)**

| View | Mean AUROC | Mean AUPRC | Mean F1 | Balanced accuracy |
|---|---|---|---|---|
| Graph (33,687 nodes) | 0.862 | 0.851 | 0.765 | 0.782 |
| Linear (4,243 core nodes) | 0.662 | 0.638 | 0.592 | 0.617 |

The graph wins AUPRC on all ten antibiotics, with a mean gain of 0.212, almost identical to the 0.216 in *E. coli*. Within-class comparisons across all eight mechanism classes are positive, with AUPRC gains from +0.116 for quinolones to +0.282 for carbapenems/monobactams. The same method gives conclusions consistent in direction and magnitude on two species and two independent datasets, directly demonstrating cross-species generalisation.

### A label-shuffled negative control

To confirm that predictive signal comes from genuine genotype–phenotype associations rather than incidental fitting of high-dimensional features, we ran a label-shuffle control on a fixed subset of 1,500 isolates across eight antibiotics: keeping the presence matrix unchanged, only the phenotype labels were randomly permuted before retraining, three times per antibiotic.

After shuffling, graph AUROC falls everywhere to 0.415–0.562, fluctuating around the chance level of 0.5; shuffled AUPRC converges to the positive rate of the corresponding antibiotic—for example ampicillin with a positive rate of 0.619 gives shuffled AUPRC 0.637, and tetracycline with 0.724 gives 0.764. Under real labels the AUROC on the same subset is 0.680–0.942, fully separated from the shuffled results. The linear view likewise returns to chance after shuffling. This rules out the possibility that logistic regression on a high-dimensional sparse matrix can attain high metrics even without genuine signal; full per-antibiotic numbers are given in Supplementary Table S22.

### Real anchoring of raw reads from the external cohort

The external validation above rests on assembled contigs, and the earlier detection-limit and mixed-community experiments make heavy use of wgsim simulated reads. To confirm these conclusions on genuine raw sequencing data, we identified the paired Illumina runs corresponding to the 762 Liverpool isolates through ENA, downloaded the raw fastq for 76 of them, and anchored the R1 and R2 paired reads directly to the graph node-representative library and MG1655, without assembly or error simulation.

**Table 13. Anchoring of real raw reads versus wgsim simulated reads (76 isolates)**

| Metric | Real raw reads | wgsim simulation |
|---|---|---|
| Graph nodes hit (mean) | 5,340 | 5,181 |
| Linear nodes hit (mean) | 3,706 | 3,698 |
| Graph mean identity | 0.893 | 0.839 |
| Graph node-set Jaccard | 0.969 | — |
| Linear node-set Jaccard | 0.998 | — |

On the same isolate, the graph node-set Jaccard between real and wgsim anchoring is 0.969 and the linear Jaccard 0.998, so the two data types identify almost the same set of genes. Graph mean identity for real reads is 0.893, 0.054 higher than the simulated 0.839; real reads hit on average 159 more graph nodes, reflecting the deeper coverage of real libraries. The graph's coverage advantage over the linear reference holds on real data as well: about 5,340 graph nodes versus 3,706 linear nodes per isolate, roughly 1,634 more nodes covered by the graph.

These results anchor the earlier simulation- and assembly-based conclusions to genuine raw data: node-representative plus minimap2 anchoring does not fail under real Illumina error, GC bias and library complexity, the graph's coverage advantage does not depend on simulation assumptions, and real-data identity and coverage are no lower than simulated. Per-isolate numbers are given in Supplementary Table S23.

---

## Discussion

The migration of reference coordinates from a single linear sequence toward a pangenome is redrawing the boundary of what genomics can observe. In human genetics the Human Pangenome Reference Consortium has erected the new coordinate system; the next question for microbiology is whether these coordinates can be carried all the way to the clinical endpoint rather than stopping at a static structural graph. PanPath answers with a reference framework that directly serves clinical resistance inference, supported by consistent evidence across five levels—coverage, phenotype, real susceptibility, real communities and an independent external cohort. The graph's advantage over the linear reference is not memory of close strains, and it holds under the stringent setting of sequence-type grouping aimed at unseen clones. The 800 paired bootstraps show that for 32 of 33 antibiotics the lower bound of the 95% confidence interval of the AUPRC difference is above zero, 29 retain q < 0.05 after Benjamini–Hochberg correction, and within-class gains are positive for all eight mechanism classes, indicating a systematic benefit of the reference structure rather than an isolated phenomenon.

The gain decomposition further pinpoints where the graph acts. Its advantage comes almost entirely from more complete gene coverage, and adjacency topology adds nothing on presence-based phenotype prediction once presence is already sufficient. We thereby draw a clear boundary around graph neural networks. In single-gene functional classification the sequence prior of a protein language model is already adequate and graph message passing adds nothing; the value of the graph lies in two distinct places—first as a reference structure providing a more complete gene space and set of coordinates, and second at the set and region level, where the neighbourhood and co-occurrence of functionally related genes are encoded into the representation geometry, supporting neighbour retrieval for unannotated nodes. Anchoring the contribution precisely in these two places is more faithful to the experimental facts than a broad claim that graph neural networks improve annotation, and it directly motivates the engineering choice of a simple linear probe over a complex online GNN.

Mechanism-first fusion embodies a principle for organising evidence: causal, transferable evidence should form the backbone, while high-dimensional associative evidence is screened and used as a supplement. Naive concatenation fails because high-dimensional noise dilutes a robust causal signal. The mutation dosage effect grounds this principle in concrete mechanism: resistance is a continuous process of progressively accumulating target sites, and a model that explicitly encodes site structure fits the real biology of quinolone resistance more closely than one learning a binary switch. The same reasoning reappears in the dual-layer design of the clinical framework, in which highly sensitive community-level functional detection and highly specific species attribution are handled in separate layers, so that completeness of resistome discovery is not sacrificed for specificity.

Set against the pangenome and metagenome methods of the last five years, PanPath occupies the stage of reaching through to phenotype. PanTax combines a pangenome graph with linear optimisation for community abundance estimation but stops at species classification and does not output resistance phenotypes [25]; Argo uses long-read overlap to label read clusters collectively and achieves species-level resistance-gene attribution, relying on the connectivity of long reads [26]; MetaCC bins on a Hi-C association graph and is concerned with metagenomic reconstruction rather than phenotype inference [27]. Each of these solves one stage of the chain. PanPath instead separates functional detection from species attribution on the same graph coordinates, fuses dual-scale gene and base evidence, and advances all the way to antibiotic-level phenotype output, calibrating an operational abundance operating line on real sequencing data (a systematic comparison of related methods is given in Supplementary Table S7).

Validation on an independent external cohort is the most direct test of transferability. On a 762-isolate cohort from a completely independent source, external graph performance matches internal cross-validation and wins 8/8, showing that the internally grouped evaluation does not overstate generalisation. Distinguishing direct labels from MIC-converted labels keeps the evidence account clean: the primary analysis relies on no extra assumption, while the breakpoint assumption of the secondary analysis is stated explicitly, and the two are not pooled. The 5% reliable operating line is a direct conclusion from real data. Errors at low abundance stem mainly from the physical limit of insufficient target coverage, and the honest treatment is to mark the evidence boundary rather than issue overconfident species-level judgments.

Three limitations remain. First, the biological verification of unannotated nodes on the transduction-style pathway is not yet complete, and the reverse-complement and recombination relations are reserved rather than fully exploited. Second, a dual-scale U-Net that would couple the two graph resolutions in a single learnable architecture remains unimplemented; the current system couples them through fixed coordinates and linear probes. Third, the framework has been validated on two Enterobacteriaceae species and on short-read Illumina data with a single long-read convergence experiment, and broader deployment across more distantly related taxa and routine long-read clinical workflows will require additional cohorts. These are extensions of an operational framework rather than threats to its central conclusions.

---

## Methods

### Overview

PanPath consists of three connected modules (Fig. 1). The first builds a dual-scale pangenome graph as the structural base; the second performs node encoding and functional annotation on the graph; the third anchors clinical sequencing reads to graph nodes and, through a dual-layer evidence framework, outputs target-species detection, abundance and resistance phenotype. The three modules share one set of node identifiers, keeping the coordinates traceable.

![Figure 1 Overall PanPath framework: three modules sharing unified node coordinates](../data/05_results/figures/panpath_framework.png)

### Dual-scale pangenome graph construction

*Sequence-variation graph.* Using complete *E. coli* genomes as input, minigraph 0.21 builds a base-level sequence graph with the `-x ggs` preset, where nodes represent conserved sequence segments and edges represent variant connections. This minigraph version does not write walk lines in the GFA, and haplotype paths are reconstructed by mapping each genome back onto the graph (`-x asm -c --vc`), with paths corresponding one-to-one to graph nodes.

*Gene-adjacency graph.* Using the full PPanGGOLiN 2.3.3 workflow, MMseqs2 clusters protein sequences, gene families serve as nodes and physical adjacency as edges. PPanGGOLiN partitions families into persistent, shell and cloud groups by gene frequency and, through the `rgp` and `spot` commands, identifies regions of genomic plasticity and insertion hotspots, corresponding to genomic islands, prophages and integrative elements.

On the 308-isolate graph, 1,467,892 genes cluster into 22,319 families forming 45,385 undirected backbone edges; the partitions are 3,277 persistent, 6,082 shell and 12,960 cloud.

*Coordinate mapping between the two scales.* Base-segment nodes and gene-family nodes differ in granularity and are joined through the contig coordinates of each genome, forming a traceable mapping chain. On the sequence-graph side, each genome is mapped back with `minigraph -x asm -c --vc`, and its contig base coordinates correspond to specific minigraph segment nodes and haplotype paths. On the gene-graph side, the anchor table (1,467,892 rows) records the locus of each gene-family node in each genome, together with the contig, start and end coordinates and strand. The same contig coordinates therefore carry two interpretations: upward to minigraph base segments and variant paths, downward to GFF-annotated loci and their family nodes. Base coordinates, loci and family nodes are thereby in one-to-one correspondence, and any node hit by a read can be traced to the physical position in a specific genome rather than residing in two unrelated graphs. The representative sequence of a node is chosen from the member loci of each family, and the 22,319 representative sequences form a topology-free flat reference library that is also the actual input to the graph anchoring index.

### Multimodal node encoding

Each gene-family node uses three feature channels, with node functional labels referenced to UniProt entries [8]. The ESM-2 (650M) protein language model encodes the representative protein into a 1,280-dimensional semantic embedding carrying sequence-homology information; a 6-mer hash spectrum of 512 dimensions, reverse-complement normalised, carries composition information; and seven structural statistics include node degree, length, family size, coverage and partition. The three channels are separately projected to 256 dimensions, and gating weights computed from the node's own features are combined by softmax-weighted fusion.

### Relational path-aware graph attention and hypergraph

Relational path-aware graph attention (R-PGAT) performs multi-head message passing on two relation-edge types: physical backbone adjacency from the gene graph and co-occurrence relations built from the gene presence/absence matrix. Node linear transformations are shared within a layer, with relation-specific attention parameters and relation embeddings, and edge weights act as additive attention biases. Three layers are stacked with residual connections and LayerNorm, and graph computation is implemented in PyTorch [17] and PyTorch Geometric [18]. Multi-label training uses focal loss, down-weighting hard examples for rare labels and relieving extreme class imbalance [20].

The haplotype hypergraph generates hyperedges from sample paths by sliding a 30-gene window with a 15-gene step; node representations are first aggregated to hyperedges, undergo Transformer self-attention on the hyperedges [19] and are then aggregated back to nodes, capturing higher-order co-occurrence at the operon and gene-cluster scale.

### Low-frequency bias and robust construction of co-occurrence

Raw co-occurrence is weighted by positive pointwise mutual information (PPMI). On the 308-isolate graph we diagnose a systematic overestimation of low-frequency events by PPMI: 52.4% of co-occurrence edges appear in only two genomes, 84% involve rare genes occurring no more than five times, and the top 10% of edges by weight all come from low-support rare pairs. Rare events are amplified by the very small PPMI denominator and contaminate node representations in message passing.

Robust co-occurrence construction uses sparse enumeration with four constraints: co-occurrence support of at least four; a hypergeometric enrichment test with p ≤ 1 × 10⁻⁴; exclusion of near-core genes with frequency at least 0.9; and Jaccard effect-size weights (at least 0.5), retaining the top ten neighbours per node. After correction the co-occurrence edges fall to 68,856, the fraction involving rare genes drops from 0.84 to 0.21, and the median Jaccard is 0.923.

### Lightweight anchoring index and read anchoring

Building a short-read index directly on all raw coding sequences fails through high redundancy—each minimizer occurs on average more than a million times and loses all discrimination. PanPath condenses the reference to one representative sequence per gene family: one representative CDS for each of the 22,319 nodes, with headers rewritten to node identifiers, giving a node-representative library of only 19 MB. Indexed with minimap2 using `-k15 -w10`, 94.5% of minimizers occur once.

Anchoring uniformly uses minimap2 with `-N 30 --secondary=yes`, allowing multiple reported candidates, and each read is assigned to the node with the highest number of matching bases. The linear control indexes the MG1655 coding sequences separately, ensuring that the only difference between graph and linear is the reference sequence itself, with identical engine, parameters and data splits.

### Base-level mutation modelling

Quinolone resistance is driven mainly by target-gene point mutations, to which gene-level presence is insensitive. We use the *E. coli* protein-variant models of CARD as the gold standard [7,10], covering resistance sites in gyrA, parC and parE, including gyrA S83 and D87, parC S80 and E84 and parE D476; virulence labels reference VFDB [9]. The three-gene references are merged into a minimap2 index, each isolate's contigs are mapped and reverse-complemented by strand and translated with the standard genetic code, with a reading-frame quality control requiring the first twelve translated amino acids to match the reference before target sites are read.

### Mechanism-first fusion

Gene-level graph evidence and base-level mutation evidence are fused with a mechanism-first strategy rather than naive high-dimensional concatenation. The causal mutation signal forms the backbone, and only within each training fold are the 100 graph nodes most relevant to the label selected (mostly mobile AMR elements, supplementing plasmid-mediated resistance) and combined with the mutations. This retains the causal main signal that transfers across lineages while letting graph evidence supplement acquired resistance not covered by mutations, and avoids high-dimensional presence diluting the mutation signal.

### Dual-layer evidence framework for complex communities

In complex communities, reads from close relatives mis-anchor to shared nodes. We first anchor the complete genomes (rather than low-depth reads) of nine background species to the node-representative index, obtaining the full set of background-explainable nodes without sampling gaps, and thereby divide all nodes into *E. coli*-specific nodes (unexplainable by the background) and taxonomically ambiguous nodes (explainable by close relatives).

The dual-layer evidence framework (DLE) separates functional detection from species attribution. The first, community functional layer retains the raw presence of all hit nodes and outputs the complete community resistome without species filtering, ensuring high sensitivity. The second, species attribution layer hard-assigns specific nodes to *E. coli* and, for ambiguous nodes, uses a global abundance posterior with an identity-margin adjustment to output soft attribution probabilities rather than hard deletion.

Species detection and abundance estimation rest on specific nodes. Using the specific-read fraction in pure culture as the calibration baseline R_PURE, abundance in a mixed sample is inferred from the specific-read fraction:

\[
\hat f = \min\!\left(\frac{\sum_{i\in\mathcal S} r_i}{N\cdot R_{\mathrm{PURE}}},\ 1\right)
\]

where \(\mathcal S\) is the set of specific nodes, \(r_i\) the read count at node \(i\) and \(N\) the total number of reads in the sample.

### Constraint-optimized attribution

The DLE species layer scores each ambiguous node independently and does not constrain whether the sum of node assignments agrees with global abundance. We additionally define constraint-optimized attribution (COA), which explicitly brings the read allocation of shared nodes into a global abundance equation. For a shared node \(i\), with read count \(r_i\), a temperature softmax over target and background identities gives a local target posterior \(p_i\), and the local expected allocation is \(c_i = r_i p_i\). Given that specific nodes already contribute \(R_{\mathcal S}\) reads, the target-read budget to be borne by shared nodes is \(T = \max(\hat f N - R_{\mathcal S}, 0)\). COA solves a bounded resource-allocation problem:

\[
\min_{\,0\le t_i\le r_i}\ \sum_i \frac{(t_i-c_i)^2}{s_i}
\quad\text{s.t.}\quad \sum_i t_i=T,\qquad s_i=\max(r_i,1)
\]

The objective keeps allocations close to the local posteriors while normalising by read count to avoid high-count nodes dominating. The KKT conditions give a closed-form parameterisation \(t_i = \mathrm{clip}(c_i - \tfrac{1}{2}\lambda s_i, 0, r_i)\), and bisection on the multiplier \(\lambda\) satisfies the equality constraint exactly within a few dozen iterations, without a general quadratic-programming solver.

### Depth normalisation

The standard resistance model is trained at a fixed depth (300,000 reads, about 16-fold coverage), while clinical sample depths vary widely. High depth additionally hits many marginal nodes with small negative coefficients whose accumulation cancels the positive signal. Before phenotype inference PanPath binomially downsamples node counts to the training depth by the target-species equivalent read count:

\[
r'_i \sim \mathrm{Binomial}(r_i,\ \rho),\qquad
\rho = \min\!\left(\frac{300\,000}{\hat f\cdot N},\ 1\right)
\]

Weak nodes naturally return to zero during downsampling, and the standard model is then applied.

### Data and evaluation protocol

The full cohort comes from the laboratory susceptibility records of BV-BRC, formerly PATRIC [22]. After cleaning, 103,094 clean resistant/susceptible pairs remain, covering 9,412 isolates and 33 antibiotics, with a median of nine labels per isolate [23]. The contigs of the 9,412 isolates were downloaded through the official interface, totalling 46 GB. For each isolate, wgsim generated 300,000 standardised R1 reads of 150 bp at 1% error rate [6], and after anchoring only evidence npz files of about 0.3 MB each were retained, with the full evidence set totalling 3.2 GB.

To rule out leakage from close strains, the main results use cross-validation grouped by Achtman sequence type (ST), so the same ST never crosses between training and test sets; grouping and evaluation are implemented in scikit-learn [16,21]. Imbalanced labels use `class_weight="balanced"`, with AUPRC as the primary criterion; statistical tests and some visualisations use R [15]. Real sequencing checks use genuine Illumina reads downloaded from ENA.

### External cohort and two label types

External validation uses the publicly available 762-isolate UK clinical *E. coli* cohort from the University of Liverpool [29]. Because the cohort uses two susceptibility methods for different antibiotics, external labels are handled in two classes. The first is disk diffusion, which directly gives S/I/R; after removing intermediate (I) labels, R = 1 and S = 0, matching the internal label convention without extra assumptions. Eight of these antibiotics match our feature columns exactly and form the external primary analysis. The second is agar dilution, which gives MIC values (mg/L) rather than category labels. We convert MIC to R/S under the EUCAST v15.0 clinical breakpoints for Enterobacterales: MIC at or below the S breakpoint is susceptible, above the R breakpoint resistant, and the technical uncertainty area (ATU) between them is removed, consistent with removing I in the disk group [28]. MIC conversion depends on the specific breakpoint version and is a secondary analysis carrying that assumption. The full breakpoint table and per-antibiotic results are given in Supplementary Table S14. The external cohort never enters training, feature selection or threshold setting at any stage, and the decision threshold is fixed at 0.5.

### Statistical analysis

The graph and linear views are evaluated on the same isolates and fold partitions, forming a paired design, and the main comparison is based on paired differences rather than independent samples. The AUPRC and AUROC differences across 33 antibiotics are tested for directional consistency with a two-sided Wilcoxon signed-rank test, with a paired effect size reported. The 95% confidence intervals of the differences are estimated by paired bootstrap resampling at the isolate level with fixed folds, for 800 resamples and random seed 20261220. Uncertainty in fold-level means is reported with between-fold t intervals. Because mechanism-class aggregation involves simultaneous tests across several antibiotics, p values are controlled for false discovery rate by the Benjamini–Hochberg method.

All stochastic processes use fixed seeds: grouped CV `random_state=20261218`, annotation split seed 2024, label-permutation control seed 77 and bootstrap seed 20261220. Unless otherwise stated, hypothesis tests are two-sided at significance level alpha = 0.05. Discrimination metrics on the fixed test set (AUROC, AUPRC, F1, balanced accuracy) are reported with sample and positive counts per antibiotic, without implicit weighting across antibiotics. Probability calibration is quantified by expected calibration error (ECE) and the Brier score, with Platt calibration fitted only on training folds before application to test folds. Statistical computation uses scikit-learn 1.9.1, SciPy 1.17.1 and R, with full versions and the resource list in the Supplementary Information.

---

## Data availability

The *E. coli* genomes and susceptibility phenotypes used in this study are from BV-BRC (taxon 562), the external clinical cohort is from the University of Liverpool DataCat (DOI:10.17638/datacat.liverpool.ac.uk/3008), with the corresponding raw sequencing reads retrieved through ENA, and the *K. pneumoniae* cohort is from BV-BRC (taxon 573). Resistance annotations use CARD, virulence factors VFDB, carbohydrate-active enzymes dbCAN3 and protein functional labels UniProt; MIC breakpoints follow EUCAST v15.0. All curated cohort lists, phenotype matrices, graph node and edge tables, anchoring evidence and external-validation data, together with accession mappings, are deposited in the project data repository (see the Zenodo archive under Code availability), and the sample size, source and version of each dataset are given in the Supplementary Information.

## Code availability

The complete code for graph construction, annotation, anchoring, modelling and evaluation, together with the scripts, environment version lists and random seeds needed to reproduce all experiments, is released on GitHub (https://github.com/<org>/PanPath), with a frozen DOI-bearing archive retained on Zenodo (https://doi.org/<zenodo-doi>). Software dependencies and version numbers are given in the Supplementary Information resource list; the principal components include minigraph 0.21, PPanGGOLiN 2.3.3, minimap2 2.31, MMseqs2, PyTorch 2.5.1, PyTorch Geometric and scikit-learn 1.9.1.

## Acknowledgements

The authors thank the data curators of BV-BRC, EBI/ENA, CARD, UniProt, VFDB, dbCAN and the University of Liverpool DataCat, and the open-source bioinformatics tool community for their contributions.

## Author contributions

(To be replaced with real author initials before submission.) A.B. and C.D. conceived the study and designed the research; A.B. implemented the pangenome graph and anchoring workflow; A.B. and E.F. developed the annotation and phenotype models; A.B. carried out the external cohort, second-species and statistical analyses; A.B. produced the visualisations and wrote the manuscript, and C.D. and E.F. revised and approved the final version. All authors read and approved the published version.

## Competing interests

The authors declare no competing interests.

## Ethics approval

This study analyses only publicly available bacterial genomes, sequencing reads and susceptibility phenotypes and involves no identifiable human subjects, human tissue or personal health information, so no ethics-committee approval was required. The isolate-level data of the external clinical cohort were de-identified at the original source.

---

## References

[1] Li H. et al. The design and construction of reference pangenome graphs with minigraph. *Genome Biol.* 21, 265 (2020).
[2] Gautreaux G. et al. PPanGGOLiN: depicting microbial pangenomes via a partition in persistent, shell and cloud groups. *PLoS Comput. Biol.* 16, e1007732 (2020).
[3] Steinegger M. & Söding J. MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets. *Nat. Biotechnol.* 35, 1026–1028 (2017).
[4] Lin Z. et al. Evolutionary-scale prediction of atomic-level protein structure with a language model. *Science* 379, 1123–1130 (2023).
[5] Li H. Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics* 34, 3094–3100 (2018).
[6] Li H. et al. wgsim: simulated sequencing reads from a reference genome. GitHub repository.
[7] Alcock B. F. et al. CARD 2023: expanded curation, support for machine learning, and resistome prediction. *Nucleic Acids Res.* 51, D690–D699 (2023).
[8] The UniProt Consortium. UniProt: the Universal Protein Knowledgebase in 2023. *Nucleic Acids Res.* 51, D523–D531 (2023).
[9] Chen L. et al. VFDB: a reference database for bacterial virulence factors. *Nucleic Acids Res.* 33, D325–D328 (2005).
[10] Jia B. et al. CARD 2017: expansion and model-centric curation. *Nucleic Acids Res.* 45, D566–D573 (2017).
[11] Garrison E. et al. Variation graph toolkit improves read mapping by representing genetic variation in the graph. *Nat. Biotechnol.* 36, 875–879 (2018).
[12] Sirén J. et al. Pangenomics enables genotyping of known structural variants in 5202 diverse genomes. *Science* 374, abg8871 (2021).
[13] Eizenga J. M. et al. Pangenome graphs. *Annu. Rev. Genomics Hum. Genet.* 21, 139–162 (2020).
[14] Armstrong J. et al. Progressive Cactus: aligning multiple genomes. *Nature* 582, 181–186 (2020).
[15] R Core Team. R: a language and environment for statistical computing. R Foundation (2024).
[16] Pedregosa F. et al. Scikit-learn: machine learning in Python. *J. Mach. Learn. Res.* 12, 2825–2830 (2011).
[17] Paszke A. et al. PyTorch: an imperative style, high-performance deep learning library. *NeurIPS* (2019).
[18] Fey M. & Lenssen J. E. Fast graph representation learning with PyTorch Geometric. *ICLR Workshop* (2019).
[19] Vaswani A. et al. Attention is all you need. *NeurIPS* (2017).
[20] Lin T. Y. et al. Focal loss for dense object detection. *IEEE Trans. Pattern Anal. Mach. Intell.* 42, 318–327 (2020).
[21] Buitinck L. et al. API design for machine learning software: the scikit-learn project. *ECML PKDD Workshop* (2013).
[22] Wattam A. R. et al. PATRIC, the bacterial bioinformatics database and analysis resource. *Nucleic Acids Res.* 42, D581–D591 (2014).
[23] Olson R. D. et al. Introducing the Bacterial and Viral Bioinformatics Resource Center (BV-BRC). *PLoS Biol.* 21, e3002180 (2023).
[24] Camacho C. et al. BLAST+: architecture and applications. *BMC Bioinformatics* 10, 421 (2009).
[25] Zhang W. et al. Strain-level metagenomic profiling using pangenome graphs with PanTax. *Genome Res.* (2026). DOI:10.1101/gr.280858.125.
[26] Chen X., Yin X., Xu X. & Zhang T. Species-resolved profiling of antibiotic resistance genes in complex metagenomes through long-read overlapping with Argo. *Nat. Commun.* 16, 1744 (2025).
[27] Du Y. & Sun F. MetaCC allows scalable and integrative analyses of both long-read and short-read metagenomic Hi-C data. *Nat. Commun.* 14, 6231 (2023).
[28] European Committee on Antimicrobial Susceptibility Testing. Breakpoint tables for interpretation of MICs and zone diameters, version 15.0. EUCAST (2025). https://www.eucast.org.
[29] University of Liverpool. Liverpool E. coli clinical isolate collection with paired phenotypic and genomic data. University of Liverpool Data Catalogue. DOI:10.17638/datacat.liverpool.ac.uk/3008.
[30] Page A. J. et al. Roary: rapid large-scale prokaryote pan genome analysis. *Bioinformatics* 31, 3691–3693 (2015).
[31] Tonkin-Hill G. et al. Producing polished prokaryotic pangenomes with the Panaroo pipeline. *Genome Biol.* 21, 180 (2020).
[32] Horsfield S. T., Tonkin-Hill G., Croucher N. J. & Lees J. A. Accurate and fast graph-based pangenome annotation and clustering with ggCaller. *Genome Res.* 33, 1622–1637 (2023).
[33] Le D. Q. et al. Efficient inference of large prokaryotic pangenomes with PanTA. *Genome Biol.* 25, 209 (2024).
[34] Bu C. et al. PGAP2: a comprehensive toolkit for prokaryotic pan-genome analysis based on fine-grained feature networks. *Nat. Commun.* 16, 9865 (2025).
[35] Jang Y. J. et al. Accurate prediction of protein function using statistics-informed graph networks (PhiGnet). *Nat. Commun.* 15, 6601 (2024).
[36] Lai B. & Xu J. Accurate protein function prediction via graph attention networks with predicted structure information (GAT-GO). *Brief. Bioinform.* 23, bbab502 (2022).
[37] Zhang G., Wang H. et al. Highly accurate classification and discovery of microbial protein-coding gene functions using FunGeneTyper. *Brief. Bioinform.* 25, bbae319 (2024).
[38] Li Y., Xu Z., Han W. et al. HMD-ARG: hierarchical multi-task deep learning for annotating antibiotic resistance genes. *Microbiome* 9, 40 (2021).
[39] Arango-Argoty G. et al. DeepARG: a deep learning approach for predicting antibiotic resistance genes from metagenomic data. *Microbiome* 6, 23 (2018).
[40] Davies T. J. et al. Discordance between different bioinformatic methods for identifying resistance genes from short-read genomic data, with a focus on Escherichia coli. *Microb. Genom.* 9, mgen001151 (2023).
[41] Clausen P. T. L. C., Aarestrup F. M. & Lund O. Rapid and precise alignment of raw reads against redundant databases with KMA. *BMC Bioinformatics* 19, 307 (2018).
[42] Antimicrobial Resistance Collaborators. Global burden of bacterial antimicrobial resistance in 2019: a systematic analysis. *Lancet* 399, 629–655 (2022).
[43] Liao W. W. et al. A draft human pangenome reference. *Nature* 617, 312–324 (2023).








