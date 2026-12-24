# Pangenome and single-reference workflows for genomic antimicrobial-resistance prediction in Escherichia coli: a harmonised comparison

> Target organism: *Escherichia coli*
> Article type: methodological research article (main text)
> Main-text display items: Figures 1–6 and Tables 1–3; supplementary material is given in *PanPath Supplementary Information* (Figures S1–S8, Tables S1–27, including the split tables S6b, S21b and S25b); references are numbered [1]–[44].

---

## Abstract

How should a reference be built when sequencing reads are used to predict bacterial resistance? We compare two reference workflows under one fixed protocol in a collection of 9,412 *Escherichia coli* isolates using sequence-type-grouped cross-validation. Across 33 phenotype tasks representing 32 drugs, an expanded species-wide family workflow yielded higher mean out-of-fold average precision than a workflow anchored to the single MG1655 strain (0.791 versus 0.575; paired difference +0.216). The classifier used family presence and did not use graph edges. Appending fixed one- and two-hop neighbourhood features gave no mean improvement in an eight-task subset, and a LightGBM sensitivity analysis—within-fold feature selection followed by gradient boosting under the same presence matrices, folds and labels—preserved the ordering of the two workflows. At a fixed 0.5 threshold the expanded workflow reached a median balanced accuracy of 0.778. The same workflow gave higher precision–recall areas for eight disk-diffusion outcomes in a single-centre UK collection, and a within-species comparison in a second species showed the same direction. The comparison does not isolate reference breadth from the other differences between the workflows. Species-level prediction in mixed samples remains exploratory.

---

## Introduction

A reference genome is the coordinate system in which sequencing reads are interpreted, and the reach of those coordinates sets the limit on what can be read from a sample. For more than two decades this system has been anchored to a single representative strain. In an open-pangenome organism such as *E. coli*, much of the accessory repertoire that governs resistance lies outside that single reference: the model strain MG1655 encodes about 4,300 genes, whereas the species holds more than twenty thousand, and the surplus is dominated by plasmid-, island- and prophage-borne genes involved in resistance, virulence and adaptation.

The cost of this limitation is concrete because it intersects the global burden of antimicrobial resistance. A systematic analysis of 204 countries and territories associated 4.95 million deaths with bacterial resistance in 2019, of which 1.27 million were directly attributable to it, with third-generation-cephalosporin- and fluoroquinolone-resistant *E. coli* among the high-burden pathogen–drug combinations [41]. As susceptibility decisions move from culture toward sequencing, reads carrying determinants absent from the reference are either dropped or forced onto a paralogous locus, and the error propagates from an incomplete gene profile to an incorrect phenotype.

A pangenome is the natural response: it integrates variation from many strains so that conserved regions form a shared backbone, variable regions form alternative paths and accessory genes are retained as nodes rather than discarded. The reference unit thereby shifts from one strain to the gene space of the species. In human genetics this transition has been accompanied by explicit measurement of its benefit—the draft human pangenome added 119 million base pairs and reduced short-read variant-discovery errors by 34% [42]. The analogous question in microbiology is quantitative rather than architectural: when a pangenome improves resistance prediction, which property of the pangenome does the work?

Two properties are routinely conflated. The first is **reference breadth**: the number and diversity of genes the library contains, which determines whether a resistance determinant is observable at all. The second is **graph topology**: the edges and paths that connect nodes and, in principle, let a model aggregate information across neighbours. A pangenome graph provides both at once, but they make different claims. Breadth is a property of the gene library and would be delivered by a flat, topology-free collection of the same sequences; topology is a property of how those sequences are connected. A classifier that receives only node-presence features and fits no edge operation cannot attribute its performance to topology. That observation does not by itself isolate breadth, because moving from one strain to a species-wide library also changes the representative sequences, the family mapping and the feature space, all at once.

This distinction frames the design of PanPath. We build a dual-scale pangenome representation—a minigraph base-level sequence graph [1] and a PPanGGOLiN gene-adjacency graph [2]—alongside an explicitly flat, edge-free library containing the same 22,319 representative gene-family sequences. We then hold the data, splits and evaluation protocol fixed while comparing the two reference workflows, reporting their overall performance difference rather than partitioning it among breadth, representative sequences and mapping rules. Sequence-type-grouped cross-validation prevents the same clonal lineage from crossing between training and test sets, guarding against the optimistic bias of random splits. We further add fixed-threshold operating characteristics, an independent external cohort, a within-species comparison in a second species and a label-shuffled negative control, and we treat mixed-species inference as exploratory rather than as a validated clinical capability.

The evidence leads to a specific conclusion. Across 33 resistance phenotypes, the expanded reference workflow raises the mean precision–recall area by 0.216 relative to the single-strain workflow. The classifier reads family presence and does not use edges, and appending fixed graph smoothing gives no positive increment. Because the two workflows change several components together, the measured difference is their joint effect rather than an isolated breadth effect, and the graph's value for this task is that it organises and makes traceable a broader library, not that its topology improves a presence-based prediction.

---

## Results

### The phenotype classifier reads family presence, not edges

PanPath read anchoring uses one representative sequence per gene family, and the phenotype classifier is a logistic regression that receives family-presence indicators and uses no edge or path information. To verify the form of the input rather than to introduce a separate measurement, we also wrote a flat representation holding the same 22,319 sequences with every edge and path removed and checked it against the matrix the classifier reads: the two are the same family-presence matrix. This check establishes that the classifier does not depend on edges; it does not constitute an independent prediction experiment, because the flat matrix is derived from the same family calls.

Table 1 compares the two reference schemes under one fixed protocol. The two node counts are not the same kind of quantity: 4,340 is the number of MG1655 coding sequences that map into the family coordinate space, whereas 22,319 is the number of species-wide gene families in the expanded library. The difference between the two rows is therefore the overall difference between the two reference workflows, not an isolated topology effect.

**Table 1. Full-cohort performance of the two reference schemes (mean across 33 phenotype columns)**

| Reference scheme | Reference units | Mean AUROC | Mean AUPRC | Mean F1 |
|---|---|---|---|---|
| Single-strain MG1655 | 4,340 mapped CDS | 0.681 | 0.575 | 0.563 |
| Expanded species-wide family library | 22,319 families | 0.845 | 0.791 | 0.739 |

The expanded library is the input regardless of whether edges are retained, because the classifier reads only family presence. The graph remains useful as the structure in which the families were derived and through which coordinates stay traceable, but the prediction itself depends on which gene families the library contains rather than on how they are connected.

### The expanded workflow exposes a larger node space

The expanded library differs from MG1655 first in what it can observe. On seven comparison genomes the overall node coverage was 99.48% for the expanded reference against 84.37% for the single strain, and the difference was concentrated in the accessory genome: the two were nearly tied in the persistent core (100% versus 99.43%), whereas the single strain recovered only 0.12% of cloud genes against 74.08% for the expanded library (Fig. 2; partition-level detail in Fig. S5). These are coverage descriptions on the same node space, not an independent holdout test; the seven genomes are present in the full construction matrix. The node space a single reference leaves unobserved is the accessory repertoire that carries acquired resistance.

![Figure 2 Node coverage on seven comparison genomes for the expanded reference and the single strain](../data/05_results/figures/wp3_coverage.png)

Under sequence-type-grouped cross-validation on the full 9,412-isolate cohort, this coverage translated into a consistent phenotype advantage across all 33 antibiotics (Fig. 3). The mean AUPRC was 0.791 for the expanded library against 0.575 for MG1655, a paired difference of 0.216, and the mean AUROC was 0.845 against 0.681. The expanded library won every comparison, with the largest absolute advantages on gentamicin, imipenem and ceftazidime, and retained a roughly fourfold AUPRC advantage even on the rarest label, meropenem (0.231 versus 0.058; 100 resistant isolates).

![Figure 3 Grouped cross-validation AUPRC across all 33 antibiotics for the expanded library versus the single strain](../data/05_results/figures/wp4_33antibiotics.png)

### Appending fixed neighbourhood features does not increase average precision

A graph could still contribute through topology if neighbour information is propagated before classification. On a subset of 2,000 isolates and eight representative antibiotics we applied a fixed, symmetrically normalised graph filter, truncating small values after each propagation. The one-hop condition keeps the original family-presence matrix and appends one set of neighbour features; the two-hop condition appends a second set. The filters themselves introduce no learnable weights, although the number of coefficients available to the downstream linear probe grows with the added columns. The same linear probe was fitted to each input.

**Table 2. Appending fixed neighbourhood features on the eight-antibiotic subset**

| Input | Feature columns | Mean AP | Paired difference vs direct family presence |
|---|---|---|---|
| MG1655 mapped to family coordinates | 22,319 | 0.4546 | −0.2617 |
| Direct family presence | 22,319 | 0.7163 | reference |
| Family presence plus one-hop features | 44,638 | 0.7078 | −0.0085 |
| Family presence plus one- and two-hop features | 66,957 | 0.7007 | −0.0156 |

Both ways of appending neighbourhood features lowered mean average precision, with mean differences of −0.0085 and −0.0156. The per-task differences ranged from −0.02270 to −0.00299 for one hop and from −0.04317 to −0.00525 for two hops (Table S21b). The decomposition file holds task-level summaries but no per-isolate predictions for these branches, so the eight related tasks cannot be treated as independent replicates and no per-isolate paired interval is available; the values are reported descriptively. This comparison is specific to the eight-antibiotic subset and the fixed filter used and does not rule out graph architectures with learned propagation.

### LightGBM sensitivity analysis preserves the workflow ordering

The main comparison uses logistic regression. To assess how robust the ordering of the two workflows is to a change in the modelling pipeline, we ran a second specification while holding the presence matrices, labels and fold assignment fixed: within each fold we selected the 2,000 strongest features by chi-square and then fitted a LightGBM classifier (300 trees, learning rate 0.05, 31 leaves, class-imbalance weighting). Feature selection is repeated inside every fold, so no test-fold information enters the step. This is a sensitivity analysis on the same 22,319-family presence inputs; it is not a reproduction of the complete PanKA pipeline, which combines an independent PanTA and Prokka toolchain with three heterogeneous feature types and cannot be paired on the frozen presence predictions without re-annotating all 9,412 genomes.

The second specification raised the macro average precision on both workflows but left their ordering intact. The expanded workflow moved from 0.791 under logistic regression to 0.857 under LightGBM, and the single-reference workflow from 0.575 to 0.618; the macro gap was 0.239 under LightGBM against 0.216 under logistic regression. The expanded workflow scored higher on all 33 tasks under both specifications. Under the fixed expanded-versus-single comparison, LightGBM exceeded logistic regression on 31 of the 33 expanded-library tasks and on 28 of the 33 single-reference tasks, and the gap between the two workflows widened on 21 tasks and narrowed on 12. The two specifications therefore agree on the direction of the workflow comparison, with the per-task values given in Table S27.

### Fixed-threshold operating characteristics and inference

Ranking metrics do not by themselves describe performance at a usable decision point. At the fixed 0.5 threshold on out-of-fold probabilities, the expanded library reached a median balanced accuracy of 0.778 across the 33 antibiotics, with median sensitivity of 0.775 and specificity of 0.878 (Fig. 4). The full per-antibiotic confusion counts are given in Table S26.

![Figure 4 Fixed-threshold sensitivity, balanced accuracy and specificity across the 33 antibiotics](../data/05_results/figures/fig4_fixed_threshold.png)

Paired bootstrap with 800 resamples (seed 20261220) provides percentile 95% confidence intervals for the paired differences, which are the primary inferential quantity. The interval for the AUPRC difference lay above zero for 32 of the 33 columns; the smallest column (amoxycillin_clavulanic_acid, n = 345) had the interval [−0.017, 0.111] crossing zero, and the AUROC intervals lay above zero for all 33. We also report the one-sided resampling count of non-positive differences without labelling it a two-sided test. The raw counts were 0 of 800 for the 32 columns and 61 of 800 for the smallest column; after adding one to numerator and denominator these become 1 of 801 and 62 of 801 (0.0774). The 33 endpoints share isolates, so they form a related family of comparisons rather than 33 separate experiments.

At the cohort level, resampling the 1,010 sequence-type units (915 known ST plus 95 singleton groups) for 2,000 effective draws (seed 20261222) gave a percentile 95% interval of [+0.1963, +0.2388] for the mean AUPRC difference. This reflects between-group sampling variation under the fixed predictions and does not include the uncertainty from retraining or re-splitting.

To check whether the advantage depends on the evaluation set, we recomputed the mean AUPRC difference on nested subsets from the same frozen out-of-fold predictions, resampling whole sequence-type units for 2,000 draws (seed 20261222); isolates with unknown ST form singleton groups. The advantage held in every stratum while shrinking on the independently auditable subset (Table 3).

**Table 3. Mean AUPRC difference across nested evaluation strata**

| Evaluation stratum | Tasks | Mean AP difference | ST groups | 95% interval |
|---|---|---|---|---|
| Full cohort, all tasks | 33 | +0.2156 | 1,010 | [+0.1963, +0.2388] |
| Full cohort, common tasks | 32 | +0.2201 | 1,010 | [+0.1998, +0.2425] |
| BioSample-auditable subset | 32 | +0.1731 | 631 | [+0.1531, +0.1950] |
| Known-ST isolates only | 33 | +0.2166 | — | point estimate only |

The two common-task rows exclude cephalothin, which leaves only 101 resistant labels in the auditable subset, so full-cohort and subset estimates use the same 32 tasks. The auditable subset contains 45,753 label pairs across 4,261 isolates; the smaller difference reflects subset selection and does not establish leakage, and the training data were not redefined. Of the 9,412 isolates, 4,261 carry a non-empty BioSample, 4,322 have a genome identifier but no BioSample and 829 have no matching accession (Table S25b); zero overlap with the construction BioSamples is established only for the 4,261 auditable isolates.

The reported precision–recall areas use the stepwise average-precision definition, summing precision against the recall increment at each threshold. A trapezoidal interpolation over the same curves changed the areas by at most 0.0047 for the expanded workflow and 0.0059 for the single-reference workflow, so the precision–recall convention does not alter the conclusions.

### Point mutations add strong within-cohort discrimination for quinolones

Gene presence is insensitive to the target-site mutations that drive much of quinolone resistance. In ciprofloxacin-labelled isolates, gyrA position 83 varied from a frequency of 0.933 in resistant isolates to 0.109 in susceptible ones, and parC position 80 from 0.896 to 0.026; a point-mutation feature alone reached an AUPRC of 0.954, above 0.861 for presence. Combining the two under a mechanism-first fusion raised AUROC to 0.984 and AUPRC to 0.970, but F1 moved from 0.945 for mutations alone to 0.936 for the fusion (Fig. 5). The fusion improves ranking while paying a small cost at the fixed threshold, a trade-off reported rather than hidden.

![Figure 5 Ciprofloxacin discrimination from presence, point mutations and their fusion](../data/05_results/figures/wp5_full_fusion.png)

The association between mutation count and resistance was strong but observational. The observed resistance rate rose from 0.019 with no mutated sites through 0.189 at one site to 0.978–0.990 at three or four sites, with a Spearman correlation of 0.888. This is a graded association in the recorded cohort, not a causal estimate of individual mutations, and it does not establish a treatment threshold or predict the effect of combination therapy.

### External validation in an enriched single-centre cohort

We applied the model trained on the full internal data, without retuning, to the University of Liverpool collection [28]. The denominators differ at each stage and are stated separately. The collection contains 762 isolates, all with genome sequences. Disk-diffusion records exist for 736 isolates; after excluding one isolate whose disk results were all intermediate or missing, 735 remain evaluable. A separate set of 736 isolates carries an assigned sequence type (696 shared, 40 novel) and 26 are untyped; the 736 typed isolates are not the same set as the 736 with disk records. The cohort was selected by susceptibility phenotype with rare phenotypes over-sampled, so it assesses relative performance under a changed distribution rather than prevalence in a consecutive population. On the eight directly interpreted disk-diffusion antibiotics, the expanded library reached a mean AUPRC of 0.772 against 0.526 for the single strain, a mean paired difference of +0.2461 with a sequence-type-group-resampled 95% interval of [+0.1945, +0.2692] and an isolate-resampled interval of [+0.2193, +0.2680] (mean AUROC 0.838 versus 0.640; Fig. 6). The MIC-converted agar-dilution analysis is reported in the Supplementary Information (S14); it shares four tasks with the disk panel and is not an independent second endpoint set, so no separate macro value is stated here and the two label types are not pooled.

![Figure 6 External cohort AUPRC for the expanded library versus the single strain, with internal–external comparison](../data/05_results/figures/wp10_external_validation.png)

MLST partitioned the 762 isolates into 696 shared ST, 40 novel ST and 26 untyped; the 736 typed isolates are the 696 shared plus 40 novel. Among the 735 evaluable isolates the corresponding counts were 673 shared, 39 novel and 23 untyped. The novel-type stratum therefore covers 39 isolates, with only 31–39 isolates per antibiotic and as few as three in one class; on this small stratum the expanded library reached mean AUPRC 0.774 against 0.635, which is exploratory rather than evidence that familiar lineages are irrelevant. The fixed-threshold results expose task-specific weaknesses: for meropenem external sensitivity was 8.3% (10 of 120 resistant isolates detected) while specificity reached 98.35%, giving balanced accuracy of 0.533, and for cefoxitin mean AUPRC fell from 0.786 internally to 0.393 externally. Full per-task counts and intervals are in the Supplementary Information. The external phenotype predictions use reads simulated from the assembled external sequences; the separate check on 76 isolates with real raw reads quantifies input agreement and is not a full-cohort clinical validation.

### Within-species comparison in a second species

In *Klebsiella pneumoniae* we compared the full species-wide family library against its persistent-family subset on ten antibiotics under grouped cross-validation. All 355 evaluated genomes belong to that species' construction matrix, so the analysis uses the cohort-wide unlabeled family space before prediction and is therefore transductive rather than a frozen independent reference. It is a within-species comparison, not a rebuilt end-to-end pipeline, and the reference definitions do not permit a direct effect-size comparison with *E. coli*. The full library (33,687 nodes) reached a mean AUPRC of 0.851 against 0.638 for the persistent subset (mean AUROC 0.862 versus 0.662), with the full library higher on all ten within-species comparisons. Within this second species, access to the full family space outperforms the persistent families; the result is presented as a separate validation design without an independent-repetition or cross-species-transfer claim.

### Mixed-species inference remains exploratory

The analyses above concern isolates and libraries; the further claim that species-level phenotypes can be recovered from a mixed metagenomic sample rests on additional, weaker evidence. In controlled mock communities built from wgsim reads [6], specific-node read fraction tracked true abundance linearly and a precision-first attribution reached node precision of 0.98, while a constraint-optimized alternative traded precision for recall without improving phenotype accuracy. On real reads with a real background, correct phenotype calls were concentrated at the higher abundance levels and errors below, with no independent, clinically representative mixed-sample validation. We therefore do not report a fixed abundance threshold as a clinical reliability boundary. The mixed-sample results are presented as an exploratory feasibility study in the Supplementary Information, including the definition of background-specific nodes and the attribution trade-offs, without a claim of validated clinical performance.

### Benchmarking against recent methods

On harmonised data, splits and metrics we compared each stage against a panel of established and contemporary methods. At the construction stage we measured family counts, partitions and resource use across the clustering-based Roary [29] and Panaroo [30], the population-graph gene caller ggCaller [31], the progressive PanTA [32], the feature-network toolkit PGAP2 [33] and PPanGGOLiN [2]. At the annotation stage we compared k-mer, fixed-GCN, ESM-MLP [4] and path-aware models on identical nodes and labels, alongside the residue-graph PhiGnet [34], the structure-attention GAT-GO [35], the language-model adapter FunGeneTyper [36] and the ARG classifiers HMD-ARG [37] and DeepARG [38]. At the inference stage we compared the learned models against direct resistance-gene hits [7, 37], the redundant-read aligner KMA [40], the long-read overlap method Argo [25], the strain-level PanTax [24] and the Hi-C binning method MetaCC [26]. Across the three stages the ordering was consistent—more complete reference coordinates, learned weights and protein-language-model priors [4] account for the measured performance, while graph propagation did not itself produce gains. Literature values for methods that could not be reproduced locally are reported with their original datasets and protocols in separate supplementary tables and are not mixed into the harmonised measurements; the short-read benchmark of Davies et al. [39] is treated as a method comparison rather than a source of clinical accuracy. The conceptual vocabulary for these comparisons follows the pangenome-graph framework [13], and the variant-graph tools vg [11] and Giraffe [12] and the multi-genome aligner Progressive Cactus [14] anchor the graph-construction terminology. A same-endpoint comparison against prior *E. coli* resistance-prediction studies, including Moradigaravand et al. [43] and PanKA [44], is provided in the Supplementary Information (Tables S24–S25), with the inputs each method can observe and the reference–cohort overlap stated explicitly.

---

## Discussion

The central question was how reference design affects a pangenome predictor, and the answer is consistent across the input-form check, the smoothing comparison and the external cohort. The classifier reads family presence and does not use edges; fixed one- and two-hop graph smoothing gave no positive increment; and the expanded reference workflow produced the large, reproducible mean precision–recall advantage of 0.216 over the single-strain workflow. Because the two workflows change the representative sequences, family mapping and feature space together, the advantage is their joint difference rather than an isolated reference-breadth effect. It is robust to the clonal grouping of the cross-validation, is retained on novel sequence types and on an external single-centre cohort, and the within-species comparison in the second species points in the same direction without a cross-species effect-size comparison. It should not be described as a benefit of graph topology.

Within the fixed operations tested here, graph message passing does not add measurable value. For single-gene functional classification, the sequence prior of a protein language model [4] already carries the discrimination measured and the path-aware model adds no increment on the frozen nodes; for presence-based phenotype prediction, node presence is sufficient and neighbour averaging slightly lowers the estimate. These findings concern the specific fixed filters and presence-based designs tested rather than learned graph architectures in general. The graph nonetheless has two genuine roles. As a reference structure it supplies a more complete, species-wide gene space and a stable coordinate system; and at the set and region level its topology encodes the neighbourhood and co-occurrence of functionally related genes, which supports retrieval and traceability even when it does not change a held-out classification score. Locating the contribution in these two roles is faithful to the measurements and directly motivates using a simple linear probe rather than an online graph network.

The mutation analysis adds a complementary lesson. Mechanism-level evidence within the cohort—the target-site mutations that determine quinolone resistance—carries strong discrimination on its own, and a mechanism-first fusion improves ranking while incurring a small fixed-threshold cost in F1. The graded association between mutation count and resistance is informative but remains observational: it is not a causal estimate of individual variants and does not justify treatment thresholds or combination-therapy claims. The same restraint applies to the broader evidence. The external cohort is enriched for selected phenotypes and dominated by familiar lineages, so it supports relative performance under a shifted distribution rather than population-level generalisation; the mixed-sample experiments establish feasibility without an independent clinical validation, and we make no claim of a fixed clinical abundance boundary.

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

Each family node combines three channels: a 1,280-dimensional ESM-2 (650M) [4] protein-language-model embedding, a reverse-complement-normalised 6-mer hash spectrum of 512 dimensions and seven structural statistics. The channels are projected to 256 dimensions and combined by softmax gating. The relational path-aware model performs multi-head self-attention [18] and message passing over backbone adjacency and co-occurrence edges, with a haplotype hypergraph built from 30-gene sliding windows. Functional labels and protein accessions are normalised against UniProt [8] and virulence loci against VFDB [9]; the deep components are implemented in PyTorch [16] with PyTorch Geometric [17]. Multi-label training uses focal loss [19], which down-weights the well-classified (easy) examples and concentrates learning on the hard, rare-label examples. Raw positive-PMI co-occurrence over-weights low-support pairs; the robust construction requires support of at least four, a hypergeometric enrichment p ≤ 10⁻⁴, exclusion of near-core genes and a Jaccard weight of at least 0.5, retaining the top ten neighbours per node.

### Anchoring and mutation extraction

A direct index over all raw coding sequences is non-discriminative under high redundancy, and a general-purpose aligner such as BLAST+ [23] offers no paralog-resolution mechanism for this redundancy. PanPath instead indexes the 22,319 representative CDS (19 MB) with minimap2 [5] using `-k15 -w10`; anchoring uses `-N 30 --secondary=yes` and assigns each read to the node with the most matching bases. The MG1655 control uses the same engine and parameters. For point mutations, CARD protein-variant models [7, 10] define resistance sites in gyrA, parC and parE; contigs are mapped, strand-adjusted and translated, with a reading-frame check before target sites are read.

### Two-layer evidence and attribution

Nine background species are anchored in full to partition nodes into target-specific and taxonomically ambiguous sets. The community layer retains all hit nodes for an unfiltered resistome; the attribution layer hard-assigns specific nodes and scores ambiguous nodes from a global abundance posterior with an identity-margin adjustment. Constraint-optimized attribution additionally solves a bounded resource-allocation problem that keeps shared-node assignments near local posteriors while matching the target-read budget, using a KKT closed form with bisection on the multiplier; feasibility diagnostics are in Table S6b. Depth normalisation binomially downsamples node counts to the fixed training depth before applying the standard model.

### Data and evaluation protocol

The internal cohort derives from BV-BRC [22] (the successor to PATRIC [21]) laboratory susceptibility records. The cleaning funnel ran from 266,659 raw laboratory records. Dropping 154,075 records with missing phenotypes left 112,584; dropping 4,069 intermediate or otherwise non-binary entries left 108,515 binary records. Repeated measurements of the same isolate–drug pair were then consolidated into 103,249 groups, and 155 groups carrying a hard within-group R/S conflict were removed, leaving 103,094 resistant/susceptible groups over 9,413 isolates carrying at least one clean label. Selecting endpoints with at least 100 resistant and 100 susceptible isolates gave 33 antibiotic label tasks and 90,185 labelled pairs over 9,412 isolates; one isolate with no label on the selected panel was removed. The two recorded names for amoxicillin/clavulanic acid refer to the same drug but are kept as two separate prediction tasks (n = 4,406 and n = 345, with no isolate overlap), so the panel covers 32 distinct drugs across 33 label tasks; all 33 tasks are weighted equally in the macro average. Each isolate was represented by 300,000 wgsim [6] simulated 150-bp R1 reads at 1% error; relative to the mean 5.191-Mb genome this corresponds to approximately 8.7-fold nominal depth, not 16-fold. Main results use Achtman sequence-type-grouped cross-validation so that no lineage crosses folds, with balanced class weights and precision–recall area as the primary criterion.

### External cohort and label types

The external cohort is the publicly available 762-isolate University of Liverpool collection, selected by phenotype with rare phenotypes over-sampled. Disk-diffusion endpoints directly give R/S after removing intermediate labels and form the primary analysis. Agar-dilution MICs are converted to R/S under EUCAST v15.0 breakpoints [27], with the intermediate band and the distinct technical-uncertainty area (ATU) removed; this is a secondary analysis carrying the breakpoint-version assumption. The two label types are not pooled. The external cohort never enters training, feature selection or threshold setting.

### Statistical analysis

The graph and single-strain views share isolates and folds, giving a paired design analysed through paired differences. The internal evaluation is five-fold sequence-type-grouped cross-validation: the resampling unit is the ST group, with isolates carrying an unknown ST treated as singleton groups, and no lineage crosses between folds. Paired isolate bootstrap with 800 resamples (seed 20261220) gives percentile 95% confidence intervals for the per-task differences, the primary inferential quantity. Cohort-level intervals resample whole ST groups—2,000 draws over the 1,010 internal groups and, for the external cohort, 5,000 draws over 170 ST groups (seed 20261222), with the group order fixed deterministically so the intervals are identical across processes; an external isolate-level interval resamples the 735 isolates for 5,000 draws. Alongside each interval we report the one-sided resampling proportion \((1+\#\{d^{(b)}\le0\})/(1+B)\), which counts non-positive paired differences and is not interpreted as a two-sided test; its smallest attainable value is 1/(B+1) = 1/801. The raw numerator is \(\#\{d^{(b)}\le0\}\) out of B, which is 0/800 for the 32 columns and 61/800 for the smallest column before the added-one correction. Precision–recall areas use the stepwise average-precision definition \(\sum_n (R_n-R_{n-1})P_n\); the trapezoidal interpolation is reported as a check. Calibration uses expected calibration error and Brier score, with Platt scaling fitted only on training folds. All stochastic steps use fixed seeds, and the resampling, cluster bootstrap and metric calculations are implemented in Python with NumPy and scikit-learn [15, 20].

---

## Data availability

The internal susceptibility records and genome accessions are from BV-BRC [22]. The external cohort and its documentation are from the University of Liverpool DataCat [28], and EUCAST v15.0 breakpoint tables [27] are used for MIC conversion. Per-antibiotic metrics, confusion matrices, bootstrap intervals and the data-cleaning funnel are provided as CSV/JSON alongside this manuscript, with the display-item source data listed in the Supplementary Information.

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
[2] Gautreau G. et al. PPanGGOLiN: depicting microbial diversity via a partitioned pangenome graph. *PLoS Comput. Biol.* 16, e1007732 (2020).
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
[15] Pedregosa F. et al. Scikit-learn: machine learning in Python. *J. Mach. Learn. Res.* 12, 2825–2830 (2011).
[16] Paszke A. et al. PyTorch: an imperative style, high-performance deep learning library. *NeurIPS* (2019).
[17] Fey M. & Lenssen J. E. Fast graph representation learning with PyTorch Geometric. *ICLR Workshop* (2019).
[18] Vaswani A. et al. Attention is all you need. *NeurIPS* (2017).
[19] Lin T. Y. et al. Focal loss for dense object detection. *IEEE Trans. Pattern Anal. Mach. Intell.* 42, 318–327 (2020).
[20] Buitinck L. et al. API design for machine learning software: the scikit-learn project. *ECML PKDD Workshop* (2013).
[21] Wattam A. R. et al. PATRIC, the bacterial bioinformatics database and analysis resource. *Nucleic Acids Res.* 42, D581–D591 (2014).
[22] Olson R. D. et al. Introducing the Bacterial and Viral Bioinformatics Resource Center (BV-BRC): a resource combining PATRIC, IRD and ViPR. *Nucleic Acids Res.* 51, D678–D689 (2023).
[23] Camacho C. et al. BLAST+: architecture and applications. *BMC Bioinformatics* 10, 421 (2009).
[24] Zhang W. et al. Strain-level metagenomic profiling using pangenome graphs with PanTax. *Genome Res.* (2026). DOI:10.1101/gr.280858.125.
[25] Chen X., Yin X., Xu X. & Zhang T. Species-resolved profiling of antibiotic resistance genes in complex metagenomes through long-read overlapping with Argo. *Nat. Commun.* 16, 1744 (2025).
[26] Du Y. & Sun F. MetaCC allows scalable and integrative analyses of both long-read and short-read metagenomic Hi-C data. *Nat. Commun.* 14, 6231 (2023).
[27] European Committee on Antimicrobial Susceptibility Testing. Breakpoint tables for interpretation of MICs and zone diameters, version 15.0. EUCAST (2025). https://www.eucast.org.
[28] University of Liverpool. Liverpool E. coli clinical isolate collection with paired phenotypic and genomic data. University of Liverpool Data Catalogue. DOI:10.17638/datacat.liverpool.ac.uk/3008.
[29] Page A. J. et al. Roary: rapid large-scale prokaryote pan genome analysis. *Bioinformatics* 31, 3691–3693 (2015).
[30] Tonkin-Hill G. et al. Producing polished prokaryotic pangenomes with the Panaroo pipeline. *Genome Biol.* 21, 180 (2020).
[31] Horsfield S. T., Tonkin-Hill G., Croucher N. J. & Lees J. A. Accurate and fast graph-based pangenome annotation and clustering with ggCaller. *Genome Res.* 33, 1622–1637 (2023).
[32] Le D. Q. et al. Efficient inference of large prokaryotic pangenomes with PanTA. *Genome Biol.* 25, 209 (2024).
[33] Bu C. et al. PGAP2: a comprehensive toolkit for prokaryotic pan-genome analysis based on fine-grained feature networks. *Nat. Commun.* 16, 9865 (2025).
[34] Jang Y. J. et al. Accurate prediction of protein function using statistics-informed graph networks (PhiGnet). *Nat. Commun.* 15, 6601 (2024).
[35] Lai B. & Xu J. Accurate protein function prediction via graph attention networks with predicted structure information (GAT-GO). *Brief. Bioinform.* 23, bbab502 (2022).
[36] Zhang G., Wang H. et al. Highly accurate classification and discovery of microbial protein-coding gene functions using FunGeneTyper. *Brief. Bioinform.* 25, bbae319 (2024).
[37] Li Y., Xu Z., Han W. et al. HMD-ARG: hierarchical multi-task learning for annotating antibiotic resistance genes. *Microbiome* 9, 40 (2021).
[38] Arango-Argoty G. et al. DeepARG: a deep learning approach for predicting antibiotic resistance genes from metagenomic data. *Microbiome* 6, 23 (2018).
[39] Davies T. J. et al. Discordance between different bioinformatic methods for identifying resistance genes from short-read genomic data, with a focus on Escherichia coli. *Microb. Genom.* 9, mgen001151 (2023).
[40] Clausen P. T. L. C., Aarestrup F. M. & Lund O. Rapid and precise alignment of raw reads against redundant databases with KMA. *BMC Bioinformatics* 19, 307 (2018).
[41] Antimicrobial Resistance Collaborators. Global burden of bacterial antimicrobial resistance in 2019: a systematic analysis. *Lancet* 399, 629–655 (2022).
[42] Liao W. W. et al. A draft human pangenome reference. *Nature* 617, 312–324 (2023).
[43] Moradigaravand D. et al. Prediction of antibiotic resistance in Escherichia coli from large-scale pan-genome data. *PLoS Comput. Biol.* 14, e1006258 (2018).
[44] Do V. H. et al. PanKA: leveraging population pangenome to predict antibiotic resistance. *iScience* 27, 110623 (2024).
