# Reference coordinates for genomic antimicrobial-resistance prediction: completeness, saturation and principled selection across bacterial species

> Target organisms: *Escherichia coli* (primary), *Staphylococcus aureus* and *Klebsiella pneumoniae* (generality)
> Article type: methodological research article (main text)
> Main-text display items: Figures 1–7 and Tables 1–6; the Supplementary Information contains Figures S1–S11 and Tables S1–S33 (including the split tables S6b, S21b and S25b). References are numbered [1]–[48].

---

## Abstract

Every inference made from sequencing reads is made inside a reference coordinate system, and the reach of those coordinates fixes what can be learned from a sample. For open-pangenome bacteria, most of the accessory repertoire that carries resistance lies outside a single reference strain, yet the question of how a reference should be built has been treated as a matter of convention rather than a measurable, optimisable problem. Here we turn reference construction into such a problem. Using 9,412 *Escherichia coli* isolates and sequence-type-grouped cross-validation over 33 resistance phenotypes, we show that a species-wide family coordinate system raises mean out-of-fold average precision from 0.575 under a single-strain reference to 0.791 (paired difference +0.216). A 25-point scaling analysis reveals the relationship governing this gain: roughly 95% of it is contributed by the intermediate, shell partition, while adding the rarest cloud partition changes performance by only 0.015; performance saturates at a third to a half of the node space, far earlier than node coverage does. The gain is larger where the starting reference is weaker and is predictable from measurable signals, defining an applicability domain over the phenotype panel. Under a genome budget, a submodular facility-location selection with a \(1-1/e\) approximation guarantee reaches 99.8% of full performance with 40 of 308 construction genomes—genomes that cover only 73% of nodes—and shows a modest advantage over matched random controls at intermediate budgets, quantified across twenty random subsets per budget. In the gram-positive species *Staphylococcus aureus*, a strict per-fold inductive evaluation that rebuilds the reference from training isolates only, on 400 isolates across eight drugs, reproduces the shell-dominated gain, while the cloud partition is neutral: its difference from persistent-plus-shell is small and the bootstrap interval crosses zero. Across all designs the classifier reads node presence, not graph edges, and fixed neighbourhood propagation gives no increment: the value of a reference lies in the completeness and traceable organisation of its coordinates, not in their adjacency topology. These results give reference construction a quantitative basis and a principled algorithm that transfer across bacterial species.

---

## Introduction

A reference genome is the coordinate system in which sequencing reads are interpreted. It supplies the axes onto which observations are placed, and the extent of those axes sets a hard limit on what can be read from a sample. For more than two decades this system has been anchored to a single representative strain. In an open-pangenome organism such as *Escherichia coli*, much of the accessory repertoire that governs resistance lies beyond that single reference: the model strain MG1655 encodes about 4,300 genes, whereas the species holds more than twenty thousand, and the surplus is dominated by plasmid-, island- and prophage-borne genes involved in resistance, virulence and adaptation.

The cost of this boundary is concrete because it intersects the global burden of antimicrobial resistance. A systematic analysis of 204 countries and territories associated 4.95 million deaths with bacterial resistance in 2019, of which 1.27 million were directly attributable to it, with third-generation-cephalosporin- and fluoroquinolone-resistant *E. coli* among the high-burden pathogen–drug combinations [41]. As susceptibility decisions move from culture toward sequencing, reads carrying determinants absent from the reference are either dropped or forced onto a paralogous locus, and the error propagates from an incomplete gene profile to an incorrect phenotype.

A pangenome is the natural response: it integrates variation from many strains so that conserved regions form a shared backbone, variable regions form alternative paths and accessory genes are retained as coordinates rather than discarded. The reference unit thereby shifts from one strain to the gene space of the species. In human genetics this transition has been accompanied by explicit measurement of its benefit—the draft human pangenome added 119 million base pairs and reduced short-read variant-discovery errors by 34% [42]. The analogous question in microbiology is quantitative rather than architectural: once a reference expands beyond a single strain, what governs the performance it delivers, and how should the coordinates be chosen?

We argue that reference construction should be treated as a scientific problem with three parts—a quantity to measure, a relationship to establish and an objective to optimise—and that two properties of an expanded reference have been conflated in answering it. The first is **reference completeness**: the number and diversity of genes the library contains, which determines whether a determinant is observable at all. The second is **graph topology**: the edges and paths that connect nodes and, in principle, let a model aggregate information across neighbours. A pangenome graph supplies both at once, but they make different claims. Completeness is a property of the coordinate library and would be delivered by a flat, topology-free collection of the same sequences; topology is a property of how those sequences are connected. A classifier that receives only node-presence features and fits no edge operation cannot attribute its performance to topology. Moving from one strain to a species-wide library also changes the representative sequences, the family mapping and the feature space simultaneously, so the two workflows do not by themselves isolate a single cause.

This framing sets the agenda of the study. We first build a dual-scale pangenome representation—a minigraph base-level sequence graph [1] and a PPanGGOLiN gene-adjacency graph [2]—alongside an explicitly flat, edge-free library containing the same 22,319 representative gene-family sequences, and hold the data, splits and evaluation protocol fixed. We then make reference construction measurable by defining completeness against the persistent–shell–cloud partition and tracing a full set of scaling and learning curves. We characterise the gain by decomposing it across partitions and resistance mechanisms and by predicting the domain in which it applies. We make the problem optimisable by selecting construction genomes under a budget through submodular maximisation, which carries an approximation guarantee [45], and compare against random subsets. Finally, we test generality rather than assume it: a strict per-fold inductive evaluation in the gram-positive *Staphylococcus aureus* and an independent rerun in *Klebsiella pneumoniae* ask whether the same relationship holds beyond a single enterobacterium.

The evidence leads to a coherent set of conclusions. The expanded coordinate system raises mean precision–recall area by 0.216 over the single strain; the gain is concentrated in the shell partition, saturates well before node coverage does and can be recovered from a small, principledly chosen fraction of construction genomes; and the same pattern holds in a second, phylogenetically distant species. Because the classifier reads presence and not edges, and fixed graph propagation gives no increment, the reference acts through the completeness and traceable organisation of its coordinates rather than through adjacency topology. The graph retains a genuine role as the structure in which those coordinates are derived, indexed and made retrievable.

---

## Results

### A unified coordinate framework with a topology-free control

PanPath comprises three connected modules sharing one set of node identifiers (Fig. 1): construction of a dual-scale pangenome representation, node encoding and functional annotation, and read anchoring with a two-layer evidence framework that outputs target detection, abundance and resistance phenotypes. The phenotype classifier is a logistic regression over family-presence indicators that uses no edge or path information. To verify the form of the input, we wrote a flat representation holding the same 22,319 sequences with every edge and path removed and checked it against the matrix the classifier reads: the two are the same family-presence matrix. The flat and graph libraries therefore differ only in the presence or absence of edges, which isolates the question of topology from that of completeness.

![Figure 1 Overall PanPath framework: three connected modules sharing unified node coordinates](../data/05_results/figures/panpath_framework.png)

Table 1 compares the two reference schemes under one fixed protocol. The node counts are different kinds of quantities: 4,340 is the number of MG1655 coding sequences that map into the family coordinate space, whereas 22,319 is the number of species-wide gene families in the expanded library. The difference between the rows is the overall difference between the two reference workflows.

**Table 1. Full-cohort performance of the two reference schemes (mean across 33 phenotype columns)**

| Reference scheme | Reference units | Mean AUROC | Mean AUPRC | Mean F1 |
|---|---|---|---|---|
| Single-strain MG1655 | 4,340 mapped CDS | 0.681 | 0.575 | 0.563 |
| Species-wide family library | 22,319 families | 0.845 | 0.791 | 0.739 |

The expanded library first differs in what it can observe. On seven comparison genomes overall node coverage was 99.48% for the expanded reference against 84.37% for the single strain, and the difference was concentrated in the accessory genome: the two were nearly tied in the persistent core (100% versus 99.43%), whereas the single strain recovered 0.12% of cloud genes against 74.08% for the expanded library (Fig. S5). Under sequence-type-grouped cross-validation on the full 9,412-isolate cohort, this coverage translated into a consistent phenotype advantage across all 33 antibiotics (Fig. 2): mean AUPRC 0.791 versus 0.575 (paired difference +0.216) and mean AUROC 0.845 versus 0.681, with the largest absolute advantages on gentamicin, imipenem and ceftazidime, and a roughly fourfold AUPRC advantage even on the rarest label, meropenem (0.231 versus 0.058; 100 resistant isolates).

![Figure 2 Grouped cross-validation AUPRC across all 33 antibiotics for the expanded library versus the single strain](../data/05_results/figures/wp4_33antibiotics.png)

### The scaling relationship: shell coordinates carry the gain, cloud coordinates do not

To measure how completeness governs performance, we fixed the frozen grouped-CV pipeline and varied the coordinate set along three axes: the three discrete partitions, a prevalence-ranked ordering at ten thresholds, and random node subsets across three seeds and four fractions (25 configurations in total). The discrete partitions define the shape of the relationship (Table 2).

**Table 2. Partition scaling of mean average precision (frozen grouped CV, 9,412 isolates)**

| Coordinate set | Node fraction | Mean genome coverage | Macro AP | Increment |
|---|---|---|---|---|
| Persistent only | 0.147 | 0.641 | 0.506 | — |
| Persistent + shell | 0.419 | 0.924 | 0.775 | +0.269 |
| All partitions | 1.000 | 1.000 | 0.791 | +0.015 |

Adding the shell partition to the persistent core raises macro AP by 0.269, whereas subsequently adding the cloud partition raises it by only 0.015. Of the total 0.284 gain over the persistent baseline, 94.7% is therefore contributed by shell coordinates and 5.3% by cloud coordinates. The same ordering appears in mean genome coverage, which climbs from 0.641 to 0.924 on adding shell and then to 1.000.

The continuous learning curves show where the value saturates (Fig. 3). Under prevalence-ranked selection, macro AP rises from 0.451 at 5% of nodes to 0.495 at 10%, 0.695 at 20% and 0.773 at 30%, then changes only marginally from 0.777 at 40% to 0.788 at 90%. The curve therefore turns over between 30% and 40% prevalence, after which additional coordinates return diminishing increments. Random node subsets tell a complementary and sharper story: at the same 10% node budget, random subsets reach 0.723–0.767 (mean 0.746), far above the 0.495 of prevalence-ranked selection. Prevalence selection spends its early budget on high-frequency, mostly persistent nodes, whereas random sampling reaches the shell and cloud coordinates that carry the discriminative signal. The choice of coordinates matters more than their raw count.

To attach uncertainty to these point values, we retained the out-of-fold probabilities for six representative coordinate sets and applied a paired isolate-level bootstrap (1,000 aligned draws). The macro-AP intervals are narrow and preserve every ordering: persistent 0.506 (95% interval 0.502–0.515), persistent-plus-shell 0.775 (0.769–0.784) and the full set 0.791 (0.784–0.799); the two prevalence-ranked sets around the turnover give 0.773 (0.767–0.781) at 30% and 0.777 (0.771–0.785) at 40%, and a random 10% subset gives 0.747 (0.740–0.755). The intervals for the shell and full sets overlap, whereas the persistent interval is well separated, quantifying the shell-dominated gain and the cloud plateau rather than asserting them from point estimates. Per-task intervals for all 33 phenotypes are tabulated in the Supplementary Information (Table S34).

![Figure 3 Scaling and learning curves: discrete partitions, prevalence-ranked curve and random node subsets](../data/05_results/figures/fig_s1_scaling.png)

### The gain is anchored to the resistance mechanism and is predictable

If the gain reflects the accessibility of accessory determinants, it should vary with the mechanism of resistance and with the strength of the starting reference. Across the 33 tasks, the paired AP gain is negatively related to baseline performance: a linear compensation fit gives slope −0.353 with intercept 0.419 (\(R^2=0.428\)), so the expanded coordinate system adds the most where the single-strain baseline is weakest. Grouping tasks by mechanism, the mean gain is 0.226 for acquired, mobile-element determinants against 0.117 for chromosomal point-mutation phenotypes, a difference of 0.109; a label-permutation test gives \(p=0.133\), so the direction is consistent with the mechanism hypothesis but the difference is not statistically significant on this panel, which we report without overstatement. An independent partition of the predictive signal assigns 4.2% to the persistent, 63.0% to the shell and 32.7% to the cloud partition, reproducing the shell dominance from the model side. Full per-task values are given in Tables S28–S29.

These measurable signals define where the expanded reference can be trusted. Classifying each task by its internal gain and external confidence interval yields 7 robust, 25 moderate and 1 boundary task; the single boundary task, ciprofloxacin, has an external confidence interval that crosses zero. A gain predictor built from baseline AP, shell and cloud signal and a quinolone indicator explains the observed task-level gains with leave-one-out \(R^2=0.376\) and correlation 0.625; its standardised coefficients are −0.081 for baseline AP, +0.041 for shell signal, −0.004 for cloud signal and −0.024 for the quinolone indicator. The reference gain is therefore largest for weak baselines with strong shell signal, and weakest for quinolone tasks—an applicability domain rather than a uniform effect (Table S31).

### Principled reference selection under a genome budget

Scaling curves describe how many coordinates are needed; a practical reference must also decide which construction genomes to sequence and include. We formalised this as maximum coverage over a 308-by-22,319 genome–node membership matrix and solved it with a facility-location greedy that, at each step, adds the genome covering the most uncovered nodes. Because the objective is monotone and submodular, the greedy order carries a \(1-1/e\) approximation guarantee [45]. At each budget the selected genomes define a node mask; we reran the identical frozen grouped-CV pipeline and compared against twenty independently sampled random genome subsets per budget, reporting the random mean, dispersion and the empirical percentile of the greedy score.

The result quantifies the economy of reference construction (Table 3, Fig. 4). Five greedy genomes retain 93.6% of full performance, ten retain 98.1% and forty retain 99.8% (macro AP 0.789); the smallest budget reaching 95% of full performance is ten genomes, and the smallest reaching 99% is forty. Performance then stays on a plateau from 40 to 150 genomes before the full 308-genome reference reaches 0.791.

**Table 3. Greedy facility-location budgets versus twenty random genome subsets per budget (macro AP)**

| Budget \(k\) | Greedy AP | % of full | Random mean (SD) | Random 2.5–97.5 range | Greedy − random | Greedy percentile |
|---|---|---|---|---|---|---|
| 5 | 0.740 | 93.6% | — | — | — | — |
| 10 | 0.776 | 98.1% | 0.770 (0.009) | 0.754–0.781 | +0.005 | 70% |
| 20 | 0.777 | 98.3% | — | — | — | — |
| 40 | 0.789 | 99.8% | 0.780 (0.004) | 0.774–0.786 | +0.009 | 100% |
| 150 | 0.789 | 99.8% | 0.789 (0.002) | 0.785–0.792 | +0.000 | 50% |
| 308 | 0.791 | 100.0% | — | — | — | — |

Random statistics are computed over twenty independent random genome subsets at each budget. The greedy percentile is the fraction of random subsets scoring below the greedy macro AP.

The greedy advantage is budget-dependent and is reported with its dispersion. At \(k=10\) the edge is small and uncertain: greedy exceeds the random mean by 0.005 (SD 0.009) and outperforms 70% of the twenty subsets, so the two designs are close at the smallest budget. At \(k=40\) the advantage is clearest: greedy is 0.009 above the random mean (SD 0.004) and scores above every one of the twenty subsets, identifying the intermediate budget as the regime where principled selection pays most. At \(k=150\) the difference collapses to 0.000 (SD 0.002, 50th percentile), because a random set of that size already covers the informative coordinates. The decisive observation is the gap between performance saturation and node-coverage saturation. Covering 50% of nodes requires 12 greedy genomes, 90% requires 99, 95% requires 135 and 99% requires 191, yet the 40 genomes that deliver 99.8% of performance cover only 73.0% of nodes. The coordinates that remain uncovered after the performance plateau are the rare, predominantly cloud nodes already shown to carry little predictive value. Reference selection and partition scaling converge on the same relationship from opposite directions (Table S32).

![Figure 4 Economy of reference selection: performance and node coverage versus genome budget, greedy versus random](../data/05_results/figures/fig_s5_selection.png)

### The scaling relationship generalises to a gram-positive species

A relationship established in one enterobacterium is not yet general. We therefore tested *Staphylococcus aureus*, a gram-positive species separated from the Enterobacteriaceae by roughly a billion years of divergence, under a strict inductive protocol. The 400 isolates are divided into five balanced folds of 80 by packing the 111 lineage groups (82 known sequence types plus singleton groups for the 30 untyped isolates), so all isolates of a lineage stay on one side of the split. Within each fold we rebuild the entire reference from the 320 training isolates: the PPanGGOLiN family graph, its persistent–shell–cloud partition, the representative sequences and the read-anchoring index. The 80 held-out isolates are then mapped onto that training-only coordinate space, and genes private to the test set have no node and therefore no feature. The five independently built references contain 7,012–7,569 nodes, and multilocus sequence types [46] define the lineage groups. No test genome contributes to family clustering, partition, representative selection or anchoring at any stage.

The shell-dominated gain reproduces under the strict inductive design (Table 4, Fig. 5). Persistent-only coordinates reach macro AP 0.411; adding the shell partition raises it to 0.792, an increment of +0.380. The full coordinate set reaches 0.793, statistically indistinguishable from persistent-plus-shell: the paired-bootstrap 95% interval for their difference is [−0.012, +0.012] and crosses zero, and the fold-level differences change sign across folds (range −0.039 to +0.019). The cloud partition is therefore neutral rather than harmful in this cohort; adding its rare nodes neither improves nor degrades mean performance. The shell partition accounts for essentially the entire gain over the persistent baseline, as in *E. coli*.

**Table 4. Strict inductive, lineage-grouped cross-validation in *S. aureus* (400 isolates, eight drugs; the reference is rebuilt from the 320 training isolates within each fold)**

| Coordinate set | Nodes across folds | Macro AP | Increment vs persistent |
|---|---|---|---|
| Persistent only | 2,127–2,147 | 0.411 | — |
| Persistent + shell | 3,503–4,191 | 0.792 | +0.380 |
| All partitions | 7,012–7,569 | 0.793 | +0.381 |

Performance tracks the resistance mechanism, as in *E. coli*. Acquired, mobile-element-driven β-lactams are predicted almost perfectly under persistent-plus-shell—methicillin 0.994 and penicillin 0.986—whereas the chromosomal point-mutation phenotype ciprofloxacin is moderate at 0.671, and low-prevalence drugs such as gentamicin (0.602) and trimethoprim/sulfamethoxazole (0.694) are harder. The eight drugs are the principal, well-sampled phenotypes for *S. aureus*. Per-drug values for all three coordinate sets are given in Table S33.

![Figure 5 Cross-species generality: lineage-grouped performance in *S. aureus* and independent inductive rerun in *K. pneumoniae*](../data/05_results/figures/fig_s6_species.png)

In *Klebsiella pneumoniae* we reran the ten tasks with the reference node space defined per fold: within each fold, only families observed in the training genomes are retained, and families carried exclusively by the test-fold genomes are absent and zeroed at prediction. The rerun gives macro AP 0.851 for the full library against 0.638 for the persistent subset (difference +0.213), and the values track the original transductive results to within \(2.9\times10^{-4}\) for the full library and \(1.3\times10^{-3}\) for the persistent subset, with the same ordering on every task. One distinction in protocol is stated precisely. The per-fold node selection is inductive, but the underlying family clustering and the persistent–shell–cloud partition are computed once on the complete 355-isolate cohort, so test genomes enter the clustering even though their private families are excluded at prediction. This residual, second-order transduction is stricter than a fixed-coordinate design but less strict than the per-fold reference rebuild used for *S. aureus*. Across the three species the shell-dominated gain is recovered under every protocol, and its magnitude is largest where the reference is rebuilt entirely within the fold.

### Topology does not add to presence-based prediction

The framework predicts that if the reference acts through completeness, propagating information across graph edges should not improve a presence-based classifier. We tested this directly on a subset of 2,000 isolates and eight representative antibiotics using a fixed, symmetrically normalised graph filter with no learnable weights; the one-hop condition appends one set of neighbour features and the two-hop condition a second, with the same linear probe fitted to each input.

**Table 5. Appending fixed neighbourhood features on the eight-antibiotic subset**

| Input | Feature columns | Mean AP | Difference vs direct presence |
|---|---|---|---|
| MG1655 mapped to family coordinates | 22,319 | 0.455 | −0.262 |
| Direct family presence | 22,319 | 0.716 | reference |
| Presence plus one-hop features | 44,638 | 0.708 | −0.009 |
| Presence plus one- and two-hop features | 66,957 | 0.701 | −0.016 |

Both ways of appending neighbour features lower mean average precision, by 0.009 and 0.016, with per-task differences from −0.023 to −0.003 for one hop and −0.043 to −0.005 for two hops (Table S21b). Combined with the flat-library input check, this locates the reference's contribution in its coordinates rather than their adjacency. The result is specific to the fixed filters and presence-based designs tested and does not rule out learned graph architectures, but it holds across every presence-based comparison in the study. The graph retains two genuine roles: it supplies a more complete, species-wide coordinate space and a stable, traceable structure for retrieval, and at the region level its topology encodes the neighbourhood and co-occurrence of functionally related genes.

### Operating characteristics, modelling robustness and statistical inference

Ranking metrics do not by themselves describe a usable decision point. At a fixed 0.5 threshold on out-of-fold probabilities, the expanded library reaches median balanced accuracy 0.778 across the 33 antibiotics, with median sensitivity 0.775 and specificity 0.878 (Fig. 6; full confusion counts in Table S26). Paired bootstrap with 800 resamples (seed 20261220) gives percentile 95% intervals for the paired differences: the AUPRC interval lies above zero for 32 of 33 columns, with the smallest column (amoxycillin_clavulanic_acid, \(n=345\)) crossing zero at [−0.017, 0.111], and the AUROC intervals lie above zero for all 33. Resampling the 1,010 sequence-type units for 2,000 draws (seed 20261222) gives a cohort-level 95% interval of [+0.196, +0.239] for the mean AUPRC difference. The advantage holds across nested evaluation strata while shrinking on the independently auditable subset (Table 6), and a label-shuffled negative control falls to chance levels (Table S22).

**Table 6. Mean AUPRC difference across nested evaluation strata**

| Evaluation stratum | Tasks | Mean AP difference | 95% interval |
|---|---|---|---|
| Full cohort, all tasks | 33 | +0.216 | [+0.196, +0.239] |
| Full cohort, common tasks | 32 | +0.220 | [+0.200, +0.243] |
| BioSample-auditable subset | 32 | +0.173 | [+0.153, +0.195] |
| Known-ST isolates only | 33 | +0.217 | point estimate |

To test robustness to the modelling pipeline, we held the presence matrices, labels and folds fixed and substituted within-fold chi-square feature selection followed by LightGBM (300 trees, learning rate 0.05, 31 leaves). The ordering is preserved: macro AP moves to 0.857 for the expanded library and 0.618 for the single strain, a gap of 0.239 against 0.216 under logistic regression, with the expanded library higher on all 33 tasks under both specifications (Table S27). Point mutations add a complementary channel for quinolones: in ciprofloxacin isolates a mutation-only feature reaches AUPRC 0.954, and a mechanism-first fusion with presence reaches 0.970 while incurring a small fixed-threshold cost in F1 (Fig. S5 region; details in Methods).

![Figure 6 Fixed-threshold sensitivity, balanced accuracy and specificity across the 33 antibiotics](../data/05_results/figures/fig4_fixed_threshold.png)

### External validation in an independent single-centre cohort

We applied the model trained on the full internal data, without retuning, to the University of Liverpool collection of 762 isolates [28]. The same collection has been analysed independently by Gerada *et al.* [48], whose Progressive Genome Segment Enhancement model predicts minimum inhibitory concentration as an ordered, continuous quantity rather than the binary resistant/susceptible endpoint used here and is compared with annotation-based and k-mer predictors rather than reference-coordinate configurations. The two studies share the underlying cohort but differ in endpoint, feature representation, comparator and design, so they address distinct questions; our use of the collection is an external test of reference-coordinate completeness, not a re-derivation of their MIC prediction. On the eight directly interpreted disk-diffusion antibiotics, the expanded library reaches mean AUPRC 0.772 against 0.526 for the single strain, a paired difference of +0.246 with a sequence-type-group-resampled 95% interval of [+0.195, +0.269] and an isolate-resampled interval of [+0.219, +0.268] (mean AUROC 0.838 versus 0.640; Fig. 7). The cohort was selected by phenotype with rare outcomes over-sampled, so it assesses relative performance under a shifted distribution rather than prevalence in a consecutive population. On the novel-sequence-type stratum (39 isolates, 31–39 per antibiotic) the expanded library reaches mean AUPRC 0.774 against 0.635. Task-specific weaknesses remain visible and are reported: external meropenem sensitivity is 8.3% at 98.35% specificity, and cefoxitin AUPRC falls from 0.786 internally to 0.393 externally. The MIC-converted agar-dilution analysis is reported separately in the Supplementary Information (Table S14) and is not pooled with the disk panel. The external predictions use reads simulated from the assembled sequences; the check on 76 isolates with real raw reads quantifies input agreement and is not a full-cohort clinical validation.

![Figure 7 External cohort AUPRC for the expanded library versus the single strain](../data/05_results/figures/wp10_external_validation.png)

### Mixed-species inference remains exploratory

The analyses above concern isolates and libraries. The further claim that species-level phenotypes can be recovered from a mixed metagenomic sample rests on weaker evidence. In controlled wgsim mock communities, specific-node read fraction tracks true abundance linearly and a precision-first attribution reaches node precision 0.98, while a constraint-optimised alternative trades precision for recall without improving phenotype accuracy. On real reads with a real background, correct calls concentrate at higher abundance and errors below, with no independent, clinically representative mixed-sample validation, so we report no fixed abundance threshold as a clinical reliability boundary. These results are presented as an exploratory feasibility study in the Supplementary Information, without a claim of validated clinical performance.

### Benchmarking against recent methods

On harmonised data, splits and metrics we compared each stage against established and contemporary methods. At construction we measured family counts, partitions and resources across Roary [29], Panaroo [30], ggCaller [31], PanTA [32], PGAP2 [33] and PPanGGOLiN [2]. At annotation we compared k-mer, fixed-GCN, ESM-MLP [4] and path-aware models on identical nodes and labels, alongside PhiGnet [34], GAT-GO [35], FunGeneTyper [36], HMD-ARG [37] and DeepARG [38]. At inference we compared the learned models against direct resistance-gene hits [7, 37], KMA [40], Argo [25], PanTax [24] and MetaCC [26]. The ordering is consistent across all three stages: more complete reference coordinates, learned weights and protein-language-model priors [4] account for the measured performance, while graph propagation does not itself produce gains. Literature values for methods not reproducible locally are reported with their original protocols in separate supplementary tables and are not mixed with the harmonised measurements. A same-endpoint comparison against prior *E. coli* studies, including Moradigaravand et al. [43] and PanKA [44], is given in Tables S24–S25 with the inputs each method can observe and the reference–cohort overlap stated explicitly.

---

## Discussion

The starting premise was that a reference is a coordinate system and that its construction should be a measurable and optimisable problem rather than a convention. The results give that problem a coherent solution across three species. Reference completeness drives prediction: expanding from a single strain to a species-wide family library raises mean precision–recall area by 0.216 in *E. coli*. The gain follows a consistent scaling relationship—about 95% of it resides in the shell partition, performance saturates at a third to a half of the node space, and the rare cloud partition adds little and is statistically neutral at small sample size. It is predictable from baseline strength and shell signal, defining an applicability domain, and it is recoverable from a small, principledly chosen genome set: 40 of 308 construction genomes deliver 99.8% of full performance while covering only 73% of nodes. The same relationship holds in the gram-positive *S. aureus* under a strict per-fold inductive design in which the reference is rebuilt from training isolates only, and in the *K. pneumoniae* rerun.

Two independent analyses converge on the role of topology. The flat-library check shows that the classifier reads an identical presence matrix whether or not edges exist, and fixed one- and two-hop propagation lowers average precision. The reference therefore acts through the completeness and traceable organisation of its coordinates, not through adjacency. This is a positive principle about where reference value resides, not merely a negative result about graphs. The graph keeps two functions that a flat list cannot provide as cleanly: it is the structure in which families are derived, indexed and kept traceable, and its region-level topology encodes the neighbourhood and co-occurrence of functionally related genes for retrieval and interpretation. The principle is scoped to the fixed filters and presence-based designs tested; learned graph architectures with trainable propagation answer a different question and are not foreclosed.

The mechanism analysis strengthens the interpretation while respecting what the data support. Acquired, mobile-element determinants gain more from an expanded reference than chromosomal point-mutation phenotypes, and the signal is concentrated in shell coordinates, but the permutation test for the mechanism contrast is not significant (\(p=0.133\), and the point-mutation channel is itself a strong predictor for quinolones). We therefore present the mechanism ordering as a consistent direction rather than a settled effect. The same restraint applies to the broader claims. The external cohort is phenotype-enriched and dominated by familiar lineages, supporting relative performance under a shifted distribution rather than population-level generalisation; the mixed-sample experiments establish feasibility without a clinical validation; and the cohort-level intervals reflect between-group sampling under fixed predictions rather than the full uncertainty of resplitting.

The study is best read as establishing the quantitative basis for a task that every sequencing-based predictor must perform: building a reference. Its practical contribution is a measured scaling relationship, a submodular selection algorithm with an approximation guarantee and a reproducible pipeline that states which inputs each method can observe. Three limitations bound the scope. Biological verification of unannotated nodes is incomplete and reverse-complement and recombination relations are reserved rather than fully used; the two graph resolutions are coupled through fixed coordinates and linear probes rather than a single learnable architecture; and validation spans three species on predominantly short-read data with one long-read convergence experiment. Extending the coordinate relationship to more distant taxa, to routine long-read workflows and to metagenomic mixtures will require additional cohorts, and the selection objective could be extended beyond coverage to incorporate diversity, phenotype balance and cost. The human pangenome effort measured its own benefit in added bases and reduced error; the analogous measurement for bacteria, advanced here, is a reference whose marginal value is known before the next genome is sequenced.

---

## Methods

### Overview

PanPath comprises three connected modules sharing one set of node identifiers (Fig. 1). The first builds a dual-scale pangenome representation; the second performs node encoding and functional annotation; the third anchors reads to representative gene-family sequences and, through a two-layer evidence framework, outputs target detection, abundance and resistance phenotypes. The flat and graph libraries use the same 22,319 representative sequences, so the only difference between them is the presence or absence of edges and paths.

### Pangenome construction

*Sequence-variation graph.* minigraph 0.21 [1] builds a base-level graph from complete *E. coli* genomes with the `-x ggs` preset; nodes are conserved sequence segments and edges are variant connections. This version does not write walk lines, so haplotype paths are reconstructed by mapping each genome back with `-x asm -c --vc`.

*Gene-adjacency graph.* PPanGGOLiN 2.3.3 [2] clusters proteins with MMseqs2 [3], treats gene families as nodes and physical adjacency as edges, and partitions families into persistent, shell and cloud groups by frequency; its `rgp` and `spot` commands identify plasticity regions and insertion hotspots. On the 308-isolate construction set, 1,467,892 genes clustered into 22,319 families with 45,385 undirected edges. One representative CDS per family forms the topology-free flat library that is also the input to the anchoring index. For *S. aureus* the same PPanGGOLiN workflow is applied independently within each cross-validation fold to the 320 training isolates, yielding a separate pangenome of 7,012–7,569 families for each fold; a fixed pangenome built from all 400 isolates (7,933 families: 2,124 persistent, 1,818 shell, 3,991 cloud) is retained only for the transductive comparison.

### Scaling, learning curves and mechanism decomposition

For S1, the frozen grouped-CV pipeline was rerun on 25 coordinate sets: the three discrete partitions, ten prevalence-ranked thresholds and twelve random node subsets (three seeds × four fractions). Each run reports node fraction, mean genome coverage, macro AP and per-task AP. For S2, the per-task gain was regressed on baseline AP (compensation fit), tasks were grouped by mechanism (acquired versus chromosomal mutation) and compared by a label-permutation test (1,000 permutations), and the predictive signal was partitioned across the three partitions. For S4, tasks were classified into an applicability domain from internal gain and external confidence intervals, and a gain predictor was evaluated by leave-one-out cross-validation.

### Principled reference selection

For S5, a 308-by-22,319 binary genome–node membership matrix was built from the anchor mapping. The facility-location objective \(F(S)=\sum_n \mathbb{1}[\exists g\in S:n\in g]\) was maximised greedily; monotonicity and submodularity give the \(1-1/e\) approximation bound [45]. The control at each budget is twenty independently sampled random genome subsets (RNG stream seeded by \(1000+k\)); for every subset the identical frozen grouped-CV pipeline is run over all 33 tasks, and the random mean, standard deviation, 2.5–97.5 percentile interval and the empirical percentile of the greedy score are recorded. Parallel workers hold the full presence matrix once through an initializer and run single-threaded BLAS (the relevant thread limits fixed before importing the numerical libraries), so the six processes do not oversubscribe the processor. The node-coverage curve was recorded for all 308 steps.

### Node encoding and annotation

Each family node combines a 1,280-dimensional ESM-2 (650M) [4] protein-language-model embedding, a reverse-complement-normalised 6-mer hash spectrum of 512 dimensions and seven structural statistics, projected to 256 dimensions and combined by softmax gating. The relational path-aware model performs multi-head self-attention [18] and message passing over backbone adjacency and co-occurrence edges. Functional labels are normalised against UniProt [8] and virulence loci against VFDB [9]; the deep components use PyTorch [16] with PyTorch Geometric [17], and multi-label training uses focal loss [19].

### Anchoring, evidence and mutation extraction

The 22,319 representative CDS (19 MB) are indexed with minimap2 [5] using `-k15 -w10`; anchoring uses `-N 30 --secondary=yes` and assigns each read to the node with the most matching bases. The MG1655 control and the *S. aureus* index use the same engine and parameters. Nine background species are anchored in full to partition nodes into target-specific and ambiguous sets; the community layer retains all hits, while the attribution layer hard-assigns specific nodes and scores ambiguous nodes from a global abundance posterior. For point mutations, CARD protein-variant models [7, 10] define resistance sites in gyrA, parC and parE; contigs are mapped, strand-adjusted and translated with a reading-frame check. *S. aureus* sequence types were assigned with MLST [46]; carriage-return characters in CRLF cohort files are stripped before path construction, and evidence files are validated for non-zero reads.

### Data and evaluation protocol

The internal cohort derives from BV-BRC [22] laboratory susceptibility records. The cleaning funnel ran from 266,659 raw records to 103,094 binary resistant/susceptible groups over 9,413 isolates; selecting endpoints with at least 100 resistant and 100 susceptible isolates gave 33 tasks and 90,185 labelled pairs over 9,412 isolates. Each isolate was represented by 300,000 wgsim [6] 150-bp R1 reads at 1% error, about 8.7-fold nominal depth over the mean 5.191-Mb genome. Main results use Achtman sequence-type-grouped five-fold cross-validation with balanced class weights and precision–recall area as the primary criterion; the *S. aureus* design groups all isolates of a lineage into one fold and treats untyped isolates as singleton groups, giving 111 groups in five balanced folds of 80 isolates, and within each fold the reference is rebuilt from the 320 training isolates before the held-out isolates are mapped onto it.

### External cohort and statistical analysis

The external cohort is the 762-isolate University of Liverpool collection [28], selected by phenotype with rare outcomes over-sampled. Disk-diffusion endpoints give R/S after removing intermediate labels; agar-dilution MICs are converted under EUCAST v15.0 breakpoints [27] with the intermediate band and ATU removed, and the two label types are not pooled. The external cohort never enters training, feature selection or threshold setting. Paired isolate bootstrap with 800 resamples (seed 20261220) gives percentile 95% intervals for per-task differences; cohort-level intervals resample whole ST groups (2,000 internal draws; 5,000 external draws, seed 20261222). Alongside each interval we report the one-sided resampling proportion \((1+\#\{d^{(b)}\le0\})/(1+B)\), which is not interpreted as a two-sided test. Precision–recall areas use the stepwise average-precision definition; calibration uses expected calibration error and Brier score with Platt scaling fitted only on training folds. All stochastic steps use fixed seeds and are implemented in Python with NumPy and scikit-learn [15, 20].

---

## Data availability

The internal susceptibility records and genome accessions are from BV-BRC [22]. The external cohort and its documentation are from the University of Liverpool DataCat [28], and EUCAST v15.0 breakpoint tables [27] are used for MIC conversion. Per-antibiotic metrics, confusion matrices, bootstrap intervals and the data-cleaning funnel are provided as CSV/JSON alongside this manuscript, with the display-item source data listed in the Supplementary Information.

## Code availability

The PanPath library, workflow scripts, environment specifications and the audit and reproduction scripts are released under an MIT licence. The code repository and the versioned archive will be available at the links below, which are placeholders to be replaced with the live GitHub and Zenodo identifiers under the authors' accounts before submission; they are not presented as working links: https://github.com/<org>/PanPath and https://doi.org/<zenodo-doi>. The repository README maps each workflow to the figures and tables it reproduces, and frozen result JSONs and rendered figures are shipped within the repository.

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
[45] Nemhauser G. L., Wolsey L. A. & Fisher M. L. An analysis of approximations for maximizing submodular set functions—I. *Math. Program.* 14, 265–294 (1978).
[46] Larsen M. V. et al. Multilocus sequence typing of total-genome-sequenced bacteria. *J. Clin. Microbiol.* 50, 1355–1361 (2012).
[47] Lakhundi S. & Zhang K. Methicillin-resistant *Staphylococcus aureus*: molecular characterization, evolution, and epidemiology. *Clin. Microbiol. Rev.* 31, e00020-18 (2018).

[48] Gerada A., Zhong Y., Harper N., Velluva A., Reza N., Dubey V., Howard A., Green P. L., Paterson S. & Hope W. Prediction of antimicrobial minimum inhibitory concentration from bacterial genomes using a scalable and interpretable machine learning approach. *npj Antimicrob. Resist.* 4, 51 (2026).
