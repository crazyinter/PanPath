# Reference breadth and graph topology in pangenome-based prediction of antimicrobial resistance in Escherichia coli

> Target organism: *Escherichia coli*
> Article type: methodological research article (main text)
> Main-text display items: Figures 1–6 and Tables 1–2; supplementary material is given in *PanPath Supplementary Information* (Figures S1–S8, Tables S1–25); references are numbered [1]–[45].

---

## Abstract

How much of the predictive value of a bacterial pangenome comes from the breadth of its reference library rather than the topology of its graph? We compared gene-family presence features with coding-sequence features from a single *Escherichia coli* reference using sequence-type-grouped cross-validation in a collection of 9,412 isolates. Across the 33 phenotype columns, the mean area under the precision–recall curve was 0.791 for the pangenome library and 0.575 for the single reference, a paired difference of 0.216. Removing the graph edges and paths left the presence matrix unchanged across all 210,066,428 isolate–family entries, and fixed one- and two-hop graph smoothing did not improve discrimination. At a fixed 0.5 decision threshold the broader reference reached a median balanced accuracy of 0.778. The same library also yielded higher precision–recall areas for eight disk-diffusion outcomes in a single-centre UK collection enriched for selected susceptibility phenotypes, and the comparison was reproduced independently in a second species. These results attribute the prediction gain to broader reference coverage, not to graph topology. The clinical performance of species-level predictions in mixed samples remains to be established.

---

## Introduction

A reference genome is the coordinate system in which sequencing reads are interpreted, and the reach of those coordinates sets the limit on what can be read from a sample. For more than two decades this system has been anchored to a single representative strain. In an open-pangenome organism such as *E. coli*, much of the accessory repertoire that governs resistance lies outside that single reference: the model strain MG1655 encodes about 4,300 genes, whereas the species holds more than twenty thousand, and the surplus is dominated by plasmid-, island- and prophage-borne genes involved in resistance, virulence and adaptation.

The cost of this limitation is concrete because it intersects the global burden of antimicrobial resistance. A systematic analysis of 204 countries and territories attributed roughly 1.27 million deaths directly to bacterial resistance in 2019 and associated 4.95 million more with it, with third-generation-cephalosporin- and fluoroquinolone-resistant *E. coli* among the high-burden pathogen–drug combinations [42]. As susceptibility decisions move from culture toward sequencing, reads carrying determinants absent from the reference are either dropped or forced onto a paralogous locus, and the error propagates from an incomplete gene profile to an incorrect phenotype.

A pangenome is the natural response: it integrates variation from many strains so that conserved regions form a shared backbone, variable regions form alternative paths and accessory genes are retained as nodes rather than discarded. The reference unit thereby shifts from one strain to the gene space of the species. In human genetics this transition has been accompanied by explicit measurement of its benefit—the draft human pangenome added 119 million base pairs and reduced short-read variant-discovery errors by 34% [43]. The analogous question in microbiology is quantitative rather than architectural: when a pangenome improves resistance prediction, which property of the pangenome does the work?

Two properties are routinely conflated. The first is **reference breadth**: the number and diversity of genes the library contains, which determines whether a resistance determinant is observable at all. The second is **graph topology**: the edges and paths that connect nodes and, in principle, let a model aggregate information across neighbours. A pangenome graph provides both at once, but they make different claims. Breadth is a property of the reference library and would be delivered by a flat, topology-free collection of the same gene sequences; topology is a property of how those sequences are connected. Distinguishing them matters because a graph-based predictor that receives only node-presence features and fits a model that does not use edges cannot attribute its performance to topology.

This distinction frames the design of PanPath. We build a dual-scale pangenome representation—a minigraph base-level sequence graph [1] and a PPanGGOLiN gene-adjacency graph [2]—alongside an explicitly flat, edge-free library containing the same 22,319 representative gene-family sequences. We then hold the data, splits and evaluation protocol fixed while varying only the reference representation, so that the contribution of breadth and topology can be separated. Sequence-type-grouped cross-validation prevents the same clonal lineage from crossing between training and test sets, guarding against the optimistic bias of random splits. We further add fixed-threshold operating characteristics, an independent external cohort, an independent repetition in a second species and a label-shuffled negative control, and we treat mixed-species inference as exploratory rather than as a validated clinical capability.

The evidence leads to a specific conclusion. Across 33 resistance phenotypes, expanding the reference from one strain to the full species-wide family library raises the mean precision–recall area by 0.216, whereas removing edges and paths changes nothing and fixed graph smoothing gives no positive increment. The gain is reference breadth, and the graph's value for this task is that it organises and makes traceable a broader library, not that its topology improves a presence-based prediction.

---

## Results

### The two reference representations encode the same input

The decisive test of whether topology contributes is whether the graph and a flat library produce different features for the predictor. PanPath read anchoring uses one representative sequence per gene family, and its phenotype model is a logistic regression that receives node-presence indicators and uses no edge information. We therefore built a flat multi-reference library containing the same 22,319 representative sequences with all edges and paths removed, and compared its presence matrix against the graph-derived matrix over the full cohort.

Across the 9,412 isolates and 22,319 families—210,066,428 entries—the two matrices were identical, with zero element-wise differences. The graph and the flat library are, for this predictor, the same input. Table 1 reports their performance against the single-strain reference; both expanded representations coincide on every metric.

**Table 1. Full-cohort performance of the three reference coordinates (mean across 33 antibiotics)**

| Reference coordinate | Nodes | Mean AUROC | Mean AUPRC | Mean F1 |
|---|---|---|---|---|
| Linear MG1655 | 4,340 | 0.681 | 0.575 | 0.563 |
| Flat multi-reference (no topology) | 22,319 | 0.845 | 0.791 | 0.739 |
| Graph (22,319 nodes + topology) | 22,319 | 0.845 | 0.791 | 0.739 |

This result places the analysis before any modelling choice: because the features are identical, no downstream comparison can attribute the gain over MG1655 to graph topology. The graph remains useful as the structure in which the families were derived and through which coordinates stay traceable, but the prediction itself depends only on which gene families the library contains.

### Broader reference coverage drives discrimination

The expanded library differs from MG1655 first in what it can observe. On seven holdout genomes the overall node coverage was 99.48% for the expanded reference against 84.37% for the single strain, and the difference was concentrated in the accessory genome: the two were nearly tied in the persistent core (100% versus 99.43%), whereas the single strain recovered only 0.12% of cloud genes against 74.08% for the expanded library (Fig. 2). The coverage that a single reference lacks is precisely the accessory repertoire that carries acquired resistance.

![Figure 2 Node coverage of the expanded reference versus the single strain on holdout genomes, partitioned by gene frequency](../data/05_results/figures/wp3_coverage.png)

Under sequence-type-grouped cross-validation on the full 9,412-isolate cohort, this coverage translated into a consistent phenotype advantage across all 33 antibiotics (Fig. 3). The mean AUPRC was 0.791 for the expanded library against 0.575 for MG1655, a paired difference of 0.216, and the mean AUROC was 0.845 against 0.681. The expanded library won every comparison, with the largest advantages on phenotypes driven by acquired accessory genes—gentamicin, trimethoprim/sulfamethoxazole and ceftazidime—and retained a roughly fourfold AUPRC advantage even on the rarest label, meropenem (0.236 versus 0.058; 100 resistant isolates).

![Figure 3 Grouped cross-validation AUPRC across all 33 antibiotics for the expanded library versus the single strain](../data/05_results/figures/wp4_33antibiotics.png)

### Fixed graph smoothing gives no positive increment

A graph could still contribute through topology even when the predictor receives presence features, if neighbour information is propagated before classification. We tested this directly on 2,000 isolates and eight representative antibiotics by fitting the same linear probe to four inputs—single-strain presence, direct family presence, and family presence smoothed by a fixed one-hop or two-hop symmetrically normalised graph filter. The fixed filters introduce adjacency topology alone, with no new learnable parameters.

**Table 2. Decomposition of the gain (mean AUPRC across eight antibiotics)**

| Input | Mean AUPRC | Increment |
|---|---|---|
| Single-strain presence | 0.455 | — |
| Direct family presence | 0.716 | Coverage +0.262 |
| One-hop graph smoothing | 0.708 | Topology −0.009 |
| Two-hop graph smoothing | 0.701 | Topology −0.016 |

Expanding the reference raised AUPRC by 0.262; layering adjacency topology produced small negative increments at both hops. Once node presence already indicates which determinants an isolate carries, averaging neighbour values slightly blurs rather than enriches the signal. Together with the identical flat-library features, this bounds the conclusion from two directions: the gain is breadth, and fixed topology does not add discriminative information.

### Fixed-threshold operating characteristics and inference

Ranking metrics do not by themselves describe performance at a usable decision point. At the fixed 0.5 threshold on out-of-fold probabilities, the expanded library reached a median balanced accuracy of 0.778 across the 33 antibiotics, with median sensitivity of 0.775 and specificity of 0.878 (Fig. 4). The full per-antibiotic confusion counts are given in the Supplementary Information.

![Figure 4 Fixed-threshold sensitivity and specificity across the 33 antibiotics](../data/05_results/figures/wp9_robust_validation.png)

Paired bootstrap with 800 resamples gave self-consistent inference: the empirical two-sided p-value, with a resolution floor of 0.00125, was below 0.05 for 32 of 33 AUPRC comparisons and all 33 AUROC comparisons, and the 95% confidence interval of the AUPRC difference lay above zero for 32 of 33. The single exception was the smallest column (amoxycillin_clavulanic_acid, n = 345), whose interval [−0.017, 0.111] crossed zero. The 33 endpoints share isolates and are not independent, so these values describe a related family of comparisons rather than 33 separate experiments; the bootstrap interval and the separate analytic Wilcoxon test are reported in distinct columns to avoid conflating their null hypotheses.

The reported precision–recall areas use the stepwise average-precision definition, summing precision against the recall increment at each threshold. A trapezoidal interpolation over the same curves differed by at most 0.0047, so the choice of precision–recall convention does not alter the conclusions.

### Point mutations add transferable discrimination for quinolones

Gene presence is insensitive to the target-site mutations that drive much of quinolone resistance. In ciprofloxacin-labelled isolates, gyrA position 83 varied from a frequency of 0.933 in resistant isolates to 0.109 in susceptible ones, and parC position 80 from 0.896 to 0.026; a point-mutation feature alone reached an AUPRC of 0.954, above 0.861 for presence. Combining the two under a mechanism-first fusion raised AUROC to 0.984 and AUPRC to 0.970, but F1 moved from 0.945 for mutations alone to 0.936 for the fusion (Fig. 5). The fusion improves ranking while paying a small cost at the fixed threshold, a trade-off reported rather than hidden.

![Figure 5 Ciprofloxacin discrimination from presence, point mutations and their fusion](../data/05_results/figures/wp5_full_fusion.png)

The association between mutation count and resistance was strong but observational. The observed resistance rate rose from 0.019 with no mutated sites through 0.189 at one site to 0.978–0.990 at three or four sites, with a Spearman correlation of 0.888. This is a graded association in the recorded cohort, not a causal estimate of individual mutations, and it does not establish a treatment threshold or predict the effect of combination therapy.

### External validation in an enriched single-centre cohort

We applied the model trained on the full internal data, without retuning, to a 762-isolate clinical cohort from the University of Liverpool [29]. The cohort was selected by susceptibility phenotype and over-sampled rare phenotypes, so it is suited to assessing relative performance under a changed distribution, not to estimating prevalence in a consecutive clinical population. On the eight directly interpreted disk-diffusion antibiotics, the expanded library reached a mean AUPRC of 0.772 against 0.526 for the single strain (mean AUROC 0.838 versus 0.640; Fig. 6). A separate set of eight MIC-only endpoints, converted under EUCAST v15.0 breakpoints, gave similar values (mean AUPRC 0.760) and is treated as secondary evidence carrying the breakpoint-version assumption rather than pooled with the disk labels.

![Figure 6 External cohort AUPRC for the expanded library versus the single strain, with internal–external comparison](../data/05_results/figures/wp10_external_validation.png)

Re-running MLST showed that the external cohort was dominated by lineages also present in training: 696 of 736 typed isolates shared a sequence type with the training set, and only 40 belonged to a novel type. On the novel-type stratum the expanded library still reached an AUPRC of 0.774, 0.217 in AUROC above the single strain, so the advantage was not simply recognition of familiar clones. The composition of the cohort is reported as it stands; the external evidence supports retention of the breadth advantage under a shifted, single-centre distribution, with narrower scope than population-level generalisation.

### Independent repetition in a second species

To test whether the breadth advantage is specific to *E. coli*, we independently rebuilt the full procedure in *Klebsiella pneumoniae*—separate graph construction, node-representative anchoring and grouped cross-validation on ten antibiotics. The species-wide library (33,687 nodes) reached a mean AUPRC of 0.851 against 0.638 for the persistent-core control (mean AUROC 0.862 versus 0.662), winning all ten within-species comparisons with a mean AUPRC gain of 0.212. This is an independent repetition within a second species rather than evidence of cross-species transfer of a single fitted model, and because the reference definitions differ, the effect sizes in the two species are not directly compared. The concordant direction and magnitude on two independently built datasets indicate that the breadth advantage is not an artefact of one species' library.

### Mixed-species inference remains exploratory

The analyses above concern isolates and libraries; the further claim that species-level phenotypes can be recovered from a mixed metagenomic sample rests on additional, weaker evidence. In controlled mock communities built from wgsim reads [6], specific-node read fraction tracked true abundance linearly and a precision-first attribution reached node precision of 0.98, while a constraint-optimized alternative traded precision for recall without improving phenotype accuracy. On real reads with a real background, correct phenotype calls were concentrated at the higher abundance levels and errors below, with no independent, clinically representative mixed-sample validation. We therefore do not report a fixed abundance threshold as a clinical reliability boundary. The mixed-sample results are presented as an exploratory feasibility study in the Supplementary Information, including the definition of background-specific nodes and the attribution trade-offs, without a claim of validated clinical performance.

### Benchmarking against recent methods

On harmonised data, splits and metrics we compared each stage against methods from the last five years. At the construction stage we measured family counts, partitions and resource use across the clustering-based Roary [30] and Panaroo [31], the population-graph gene caller ggCaller [32], the progressive PanTA [33], the feature-network toolkit PGAP2 [34] and PPanGGOLiN [2]. At the annotation stage we compared k-mer, fixed-GCN, ESM-MLP [4] and path-aware models on identical nodes and labels, alongside the residue-graph PhiGnet [35], the structure-attention GAT-GO [36], the language-model adapter FunGeneTyper [37] and the ARG classifiers HMD-ARG [38] and DeepARG [39]. At the inference stage we compared the learned models against direct resistance-gene hits [7, 38], the redundant-read aligner KMA [41], the long-read overlap method Argo [26], the strain-level PanTax [25] and the Hi-C binning method MetaCC [27]. Across the three stages the ordering was consistent—more complete reference coordinates, learned weights and protein-language-model priors [4] account for the measured performance, while graph propagation did not itself produce gains. Literature values for methods that could not be reproduced locally are reported with their original datasets and protocols in separate supplementary tables and are not mixed into the harmonised measurements; the short-read benchmark of Davies et al. [40] is treated as a method comparison rather than a source of clinical accuracy. The conceptual vocabulary for these comparisons follows the pangenome-graph framework [13], and the variant-graph tools vg [11] and Giraffe [12] and the multi-genome aligner Progressive Cactus [14] anchor the graph-construction terminology. A same-endpoint comparison against prior *E. coli* resistance-prediction studies, including Moradigaravand et al. [44] and PanKA [45], is provided in the Supplementary Information (Tables S24–S25), with the inputs each method can observe and the reference–cohort overlap stated explicitly.

---

## Discussion

The central question was which property of a pangenome carries its predictive value, and the answer is consistent across several independent tests. The graph and a flat, edge-free library produced identical presence features over 210 million entries; fixed one- and two-hop graph smoothing gave no positive increment; and the only large, reproducible gain came from expanding the reference from one strain to 22,319 species-wide families. The mean precision–recall advantage of 0.216 is therefore a reference-breadth effect. It is robust to the clonal grouping of the cross-validation, is retained on novel sequence types and on an external single-centre cohort, and is reproduced at a similar magnitude in a second species, but it should not be described as a benefit of graph topology.

This draws a clear boundary around graph neural networks for the tasks examined. For single-gene functional classification, the sequence prior of a protein language model [4] is already adequate and graph message passing adds no measurable increment; for presence-based phenotype prediction, node presence is sufficient and neighbour averaging slightly degrades the estimate. The graph nonetheless has two genuine roles. As a reference structure it supplies a more complete, species-wide gene space and a stable coordinate system; and at the set and region level its topology encodes the neighbourhood and co-occurrence of functionally related genes, which supports retrieval and traceability even when it does not change a held-out classification score. Locating the contribution in these two roles is faithful to the measurements and directly motivates using a simple linear probe rather than an online graph network.

The mutation analysis adds a complementary lesson. Transferable, mechanism-level evidence—the target-site mutations that determine quinolone resistance—carries strong discrimination on its own, and a mechanism-first fusion improves ranking while incurring a small fixed-threshold cost in F1. The graded association between mutation count and resistance is informative but remains observational: it is not a causal estimate of individual variants and does not justify treatment thresholds or combination-therapy claims. The same restraint applies to the broader evidence. The external cohort is enriched for selected phenotypes and dominated by familiar lineages, so it supports relative performance under a shifted distribution rather than population-level generalisation; the mixed-sample experiments establish feasibility without an independent clinical validation, and we make no claim of a fixed clinical abundance boundary.

The study is best read as a retrospective, harmonised method comparison. Its practical contribution is a measured statement about what reference design buys for genotype-to-phenotype prediction, together with a reproducible pipeline and an explicit accounting of which inputs each method can observe. Three limitations bound its scope. Biological verification of unannotated nodes on the transduction-style pathway is incomplete, and reverse-complement and recombination relations are reserved rather than fully used; the two graph resolutions are coupled through fixed coordinates and linear probes rather than a single learnable architecture; and validation spans two Enterobacteriaceae on short-read data with one long-read convergence experiment. Deployment on more distant taxa and routine long-read workflows will require additional cohorts.

---

## Methods

### Overview

PanPath comprises three connected modules sharing one set of node identifiers (Fig. 1). The first builds a dual-scale pangenome representation; the second performs node encoding and functional annotation; the third anchors sequencing reads to representative gene-family sequences and, through a two-layer evidence framework, outputs target detection, abundance and resistance phenotypes. The flat and graph libraries use the same 22,319 representative sequences, so the only difference between them is the presence or absence of edges and paths.

![Figure 1 Overall PanPath framework: three connected modules sharing unified node coordinates](../data/05_results/figures/panpath_framework.png)

### Pangenome construction

*Sequence-variation graph.* minigraph 0.21 [1] builds a base-level graph from complete *E. coli* genomes with the `-x ggs` preset; nodes are conserved sequence segments and edges are variant connections. This version does not write walk lines, so haplotype paths are reconstructed by mapping each genome back with `-x asm -c --vc`.

*Gene-adjacency graph.* PPanGGOLiN 2.3.3 [2] clusters proteins with MMseqs2 [3], treats gene families as nodes and physical adjacency as edges, and partitions families into persistent, shell and cloud groups by frequency; its `rgp` and `spot` commands identify plasticity regions and insertion hotspots. On the 308-isolate construction set, 1,467,892 genes clustered into 22,319 families with 45,385 undirected edges (3,277 persistent, 6,082 shell, 12,960 cloud). The two scales are joined through contig coordinates, giving a traceable chain from base segments and haplotype paths to annotated loci and family nodes. One representative CDS per family forms the topology-free flat library that is also the input to the anchoring index.

### Node encoding and annotation

Each family node combines three channels: a 1,280-dimensional ESM-2 (650M) [4] protein-language-model embedding, a reverse-complement-normalised 6-mer hash spectrum of 512 dimensions and seven structural statistics. The channels are projected to 256 dimensions and combined by softmax gating. The relational path-aware model performs multi-head self-attention [19] and message passing over backbone adjacency and co-occurrence edges, with a haplotype hypergraph built from 30-gene sliding windows. Functional labels and protein accessions are normalised against UniProt [8] and virulence loci against VFDB [9]; the deep components are implemented in PyTorch [17] with PyTorch Geometric [18]. Multi-label training uses focal loss [20], which down-weights the well-classified (easy) examples and concentrates learning on the hard, rare-label examples. Raw positive-PMI co-occurrence over-weights low-support pairs; the robust construction requires support of at least four, a hypergeometric enrichment p ≤ 10⁻⁴, exclusion of near-core genes and a Jaccard weight of at least 0.5, retaining the top ten neighbours per node.

### Anchoring and mutation extraction

A direct index over all raw coding sequences is non-discriminative under high redundancy, and a general-purpose aligner such as BLAST+ [24] offers no paralog-resolution mechanism for this redundancy. PanPath instead indexes the 22,319 representative CDS (19 MB) with minimap2 [5] using `-k15 -w10`; anchoring uses `-N 30 --secondary=yes` and assigns each read to the node with the most matching bases. The MG1655 control uses the same engine and parameters. For point mutations, CARD protein-variant models [7, 10] define resistance sites in gyrA, parC and parE; contigs are mapped, strand-adjusted and translated, with a reading-frame check before target sites are read.

### Two-layer evidence and attribution

Nine background species are anchored in full to partition nodes into target-specific and taxonomically ambiguous sets. The community layer retains all hit nodes for an unfiltered resistome; the attribution layer hard-assigns specific nodes and scores ambiguous nodes from a global abundance posterior with an identity-margin adjustment. Constraint-optimized attribution additionally solves a bounded resource-allocation problem that keeps shared-node assignments near local posteriors while matching the target-read budget, using a KKT closed form with bisection on the multiplier. Depth normalisation binomially downsamples node counts to the fixed training depth before applying the standard model.

### Data and evaluation protocol

The internal cohort derives from BV-BRC [23] (the successor to PATRIC [22]) laboratory susceptibility records. The cleaning funnel ran from 266,659 raw records to 103,094 resistant/susceptible pairs over 9,412 isolates after removing missing, intermediate and conflicting entries; selecting endpoints with at least 100 resistant and 100 susceptible isolates gave 33 antibiotic columns and 90,185 labelled pairs. The two spellings of amoxicillin/clavulanic acid were verified as one drug and merged, leaving 32 distinct drugs across 33 columns. Each isolate was represented by 300,000 wgsim [6] simulated 150-bp R1 reads at 1% error; relative to the mean 5.191-Mb genome this corresponds to approximately 8.7-fold nominal depth, not 16-fold. Main results use Achtman sequence-type-grouped cross-validation so that no lineage crosses folds, with balanced class weights and precision–recall area as the primary criterion.

### External cohort and label types

The external cohort is the publicly available 762-isolate University of Liverpool collection, selected by phenotype with rare phenotypes over-sampled. Disk-diffusion endpoints directly give R/S after removing intermediate labels and form the primary analysis. Agar-dilution MICs are converted to R/S under EUCAST v15.0 breakpoints [28], with the intermediate band and the distinct technical-uncertainty area (ATU) removed; this is a secondary analysis carrying the breakpoint-version assumption. The two label types are not pooled. The external cohort never enters training, feature selection or threshold setting.

### Statistical analysis

The graph and single-strain views share isolates and folds, giving a paired design analysed through paired differences. Paired bootstrap with 800 resamples (seed 20261220) provides percentile 95% confidence intervals and an empirical two-sided p-value, \((1+\#\{d^{(b)}\le0\})/(1+B)\), with a resolution floor of 1/(B+1) = 0.00125. A separate analytic Wilcoxon signed-rank test, with Benjamini–Hochberg correction across the 33 related endpoints, is reported in distinct columns and its null hypothesis stated; underflowed analytic p-values are reported as below machine precision rather than as zero. Because the endpoints share isolates, the BH values describe a related family of comparisons. Precision–recall areas use the stepwise average-precision definition \(\sum_n (R_n-R_{n-1})P_n\); the trapezoidal interpolation is reported as a check. Calibration uses expected calibration error and Brier score, with Platt scaling fitted only on training folds. All stochastic steps use fixed seeds, and hypothesis tests are two-sided at alpha = 0.05; resampling and analytic tests are implemented in R [15] and scikit-learn [16, 21].

---

## Data availability

The internal susceptibility records and genome accessions are from BV-BRC [23]. The external cohort and its documentation are from the University of Liverpool DataCat [29], and EUCAST v15.0 breakpoint tables [28] are used for MIC conversion. Per-antibiotic metrics, confusion matrices, bootstrap intervals and the data-cleaning funnel are provided as CSV/JSON alongside this manuscript, with the display-item source data listed in the Supplementary Information.

## Code availability

The PanPath library, workflow scripts, environment specifications and the audit and reproduction scripts are released under an MIT licence at https://github.com/<org>/PanPath, with a versioned archive deposited at https://doi.org/<zenodo-doi>. The repository README maps each workflow to the figures and tables it reproduces.

## Acknowledgements

Computational resources and software used are listed in the Supplementary Information.

## Author contributions

A.B. designed the study, built the pipeline and performed the analyses. C.D. supervised the work, interpreted the results and wrote the manuscript with A.B. All authors approved the final version.

## Competing interests

The authors declare no competing interests.

## Ethics approval

The study used publicly available, de-identified genomic and susceptibility data and required no new ethical approval.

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
[23] Olson R. D. et al. Introducing the Bacterial and Viral Bioinformatics Resource Center (BV-BRC): a resource combining PATRIC, IRD and ViPR. *Nucleic Acids Res.* 51, D678–D689 (2023).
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
[38] Li Y., Xu Z., Han W. et al. HMD-ARG: hierarchical multi-task learning for annotating antibiotic resistance genes. *Microbiome* 9, 40 (2021).
[39] Arango-Argoty G. et al. DeepARG: a deep learning approach for predicting antibiotic resistance genes from metagenomic data. *Microbiome* 6, 23 (2018).
[40] Davies T. J. et al. Discordance between different bioinformatic methods for identifying resistance genes from short-read genomic data, with a focus on Escherichia coli. *Microb. Genom.* 9, mgen001151 (2023).
[41] Clausen P. T. L. C., Aarestrup F. M. & Lund O. Rapid and precise alignment of raw reads against redundant databases with KMA. *BMC Bioinformatics* 19, 307 (2018).
[42] Antimicrobial Resistance Collaborators. Global burden of bacterial antimicrobial resistance in 2019: a systematic analysis. *Lancet* 399, 629–655 (2022).
[43] Liao W. W. et al. A draft human pangenome reference. *Nature* 617, 312–324 (2023).
[44] Moradigaravand D. et al. Prediction of antibiotic resistance in Escherichia coli from large-scale pan-genome data. *PLoS Comput. Biol.* 14, e1006258 (2018).
[45] Do V. H. et al. PanKA: leveraging population pangenome to predict antibiotic resistance. *iScience* 27, 110623 (2024).
