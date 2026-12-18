# One gene, four guides: how much of a CRISPRi Perturb-seq response belongs to the gene, and how much to the guide RNA?

**Leonid Klarov, Niranjani Adikessavane**

Mohamed bin Zayed University of Artificial Intelligence (MBZUAI), Abu Dhabi, UAE

CBIO7102 course project — final report

---

## Abstract

Perturb-seq screens pool the cells of several guide RNAs per gene into one "gene response", and these profiles now train virtual-cell models. We asked how much of such a response belongs to the gene and how much to one guide, judged not against zero but against how well a guide reproduces itself. In a K562 day-14 CRISPRi screen of 16 genes × 4 guides, a guide's response is a 50-vector of Hallmark programme scores and the excess disagreement E is the distance between two guides minus that between two cell samples of one guide. The four guides of a gene span a median of 32.5 bp, yet in 9 of 16 genes they silence the target to different depths and in 4 of 16 one guide carries a response its siblings do not, partly through off-target silencing. Among targets strong enough to estimate, a median of 13% of the between-guide distance is reagent rather than noise against 1.5% for CRISPR knockout on the same cells, and over the twelve genes measured both ways the difference is significant (paired Wilcoxon p = 0.0005). Doubling the cell budget lowers the noise floor without lowering E, so the reagent share grows rather than shrinks. Nothing predicts which guide will differ, and the reason is structural: across 502 transcription factors a median of zero distinguish a gene's four guides. Pooling three guides to predict a fourth beats one guide in only 2 of 16 genes by direction, though in 14 by magnitude.

---

## Introduction

Perturb-seq silences one gene per cell and reads that cell's whole transcriptome [2, 3, 11]. In CRISPR interference a dead Cas9 fused to a KRAB repressor is led to a gene's transcription start by a 20-nucleotide guide RNA, where it recruits KAP1 and SETDB1 and closes the chromatin [4]. Because a single guide may be weak or bind where it was not designed to, screens use several guides per gene and pool the cells into one profile. Those profiles now train models that predict perturbation effects, and such models have not beaten simple additive linear baselines [12], which points at the data rather than the architecture.

Pooling assumes the guides are replicates, and three things can go wrong (Figure 1). Under H-A all guides push the cell one way and differ only in amplitude, so pooling costs amplitude but not identity. Under H-B at least one guide adds a response of its own, through an off-target site in another promoter say, so part of the gene label belongs to the reagent. Under H-C there are too few cells to tell the two apart. Guide concordance [1], seed-driven off-targets [5] and per-guide variability [9] are known. Our question is narrower: how far do guides of one gene disagree *relative to how far one guide disagrees with itself*? Only that contrast separates a reagent difference from a measurement limit. The deliverable is advice on building training data, not a claim about any one gene.

![fig](fig/fig01_hypotheses.png)

**Figure 1.** A guide's response as a point in the 50-dimensional programme space, controls at the origin. **a–c**, the three hypotheses. **d**, the yardstick: *same* (olive) within one guide, *other* (teal) between guides, E = *other* − *same*.

---

## Methods

**Data.** The day-14 K562 CRISPRi capture of Drepanos et al. [1] (dCas9–ZIM3-KRAB), Zenodo record 21282294, holds 111,899 cells and 95 guide labels: 85 target a gene, 10 are intergenic controls covering 15,188 cells. Sixteen targets carry four distinct spacers; the rest carry three or one and were excluded from the four-guide analyses. We kept the authors' quality control and guide assignments, as raw guide counts are not distributed. For comparison we used the knockout capture from the same deposit — same genes, cells and laboratory — the day-7, day-10 and A549 captures (Zenodo 20722064), and an external ECCITE-seq panel [6, 10] (Zenodo 10520190).

**The frozen representation.** Every comparison runs on one representation, computed once and never retuned: nothing in it changed after results were seen. Counts are depth-normalised as y = log(1 + 10⁴·x/L) over all 30,282 genes and a gene is kept if detected in 1% of calibration controls; a programme score is the mean of y over the measurable members of one of the 50 MSigDB Hallmark sets [8] with the target gene removed; a guide's response is the 50-vector of effect sizes in control-cell SD units. Intergenic controls are split into disjoint calibration, construction and evaluation pools, stratified within each of the ten control guides, and seed 20260930 fixes every partition and resampling stream. The repository carries the full specification. Our fold changes agree with the authors' published differential-expression table (Zenodo 21136747) at Pearson r = 0.910 over 1,000,026 pairs, and repeating the measurement in four further programme spaces moves E by up to 0.12 per target while preserving the gene ranking (Spearman 0.89–0.97) and the headline share (9.6–13.1%).

**Precision-relative disagreement.** The project's central measurement. For each guide we drew 120 cells without replacement and split them into a 60-cell construction sample and a disjoint 60-cell reference, 100 times. Distance is d = 1 − cos θ: composition only, blind to strength. **same** is d within one guide, between its two cell samples; **other** is d between guides of the same gene; **E = other − same** is the excess surviving once sampling noise is subtracted. Raw *other* confounds a reagent difference with how precisely each guide was measured, which is why we report E. A target is **decidable** if same ≤ 0.75; the **reagent share** is E/other. The measurement was repeated at 120 + 120.

**Target knockdown.** Knockdown is log2 of the ratio of means, taking the mean *before* the logarithm, because most cells carry zero counts for a sparsely detected target and averaging logged values would be dominated by those zeros. We also recorded the detection fraction, the share of a guide's cells with a non-zero target count. On this scale 5% of control (log2 = −4.32) is the misassignment floor [7]: the level below which differences cannot be interpreted, because a fraction f of labelled cells that were never silenced holds the mean at f times control.

**Guide-level analyses.** Knockdown heterogeneity across a gene's four guides was tested with Cochran's Q, which asks whether four estimates are consistent with one true value given their standard errors; a non-significant Q is absence of evidence, not evidence of equality. For the transcriptome, guides were subsampled to equal cell number and tested with a Wilcoxon against depth-matched controls at Benjamini–Hochberg q < 0.05, control-versus-control as a null; a gene moved by one guide only is private. Off-target sites came from two independent searches of hg38 promoters, each with shuffled spacers as a null.

**Chromatin and sequence features.** All 95 spacers mapped uniquely and NGG-adjacently to GRCh38 (Ensembl 113) by exact matching with PAM checking. For each guide we extracted DNase, ATAC, H3K4me3, H3K27ac and CTCF signal from ENCODE K562 tracks [13], spacer GC, local GC over ±250 bp, CpG observed-over-expected and offset from the design start (Figure 2), and binary occupancy for 502 K562 transcription-factor ChIP-seq experiments. Because the question is why the guides *of one gene* differ, every feature was tested by **exact within-gene permutation** over all 24 label permutations, with Holm correction. Between-gene estimators do not answer it, which is why an earlier random-intercept model showing local GC predicting knockdown was withdrawn: it blends the two contrasts, and GC varies seven times more between genes than within.

![fig](fig/fig02_promoter_pdha1.png)

**Figure 2.** Promoter-scale view of PDHA1: ENCODE K562 DNase, ATAC, H3K4me3, H3K27ac and CTCF signal, the cCRE class strip, and the four spacers with their offsets and knockdown depths.

---

## Results

**The four guides of a gene are neighbours, not independent probes.** Across the sixteen targets the median distance from a gene's first guide to its last is 32.5 bp; the widest set, COTL1, spans 189 bp between the midpoints of its outermost protospacers, 203 bp between their offsets from the design start. Of the 114 within-target pairs, 57 overlap and 11 are single-nucleotide frame shifts. PDHA1 in Figure 2 is typical: four guides inside one promoter-like element, within 30 bp of each other. This follows from a design programme that puts guides just downstream of the transcription start, and it makes the disagreement below more surprising rather than less.

**Guides of one gene silence it to different depths.** In 9 of 16 genes the four guides differ by more than measurement noise, median spread 1.49 log2 (Figure 3). COTL1 is the clearest case: g1 leaves 76% of the transcript while its siblings leave 8% to 16%. The genes not called are not genes whose guides agree; they are genes we could not resolve. Target detection in control cells ranges from 2% to 82% and every unresolved gene sits at the low end: SPAG7's guides span 2.74 log2 and are still not called, because its target is seen in 2% of its cells.

![fig](fig/fig03_knockdown_per_guide.png)

**Figure 3.** Target knockdown per guide, sixteen targets. Thin bars, 95% cell bootstrap; thick bars, guide cells only; lines above, same-site pairs; dotted line, the 5% misassignment floor [7]. Labels give the Cochran's Q verdict.

**Precision is the binding constraint.** Measured against the within-guide floor, 12 of 16 targets have same > 0.75: two samples of one guide already point in almost unrelated directions (Figure 4, Table 2). These are undecidable at this budget, which is not evidence that their guides agree. The count belongs to this capture and control pool: against a pool mixing in knockout controls from a separate day-14 library no target clears 0.75 (9 of 15 weakly repeatable on day 7, 8 of 15 on day 10). Only CTBP1 (0.341), RPL29 (0.405), PDHA1 (0.443) and NDUFV2 (0.517) support a per-gene estimate.

![fig](fig/fig04_precision_excess.png)

**Figure 4.** Precision and excess at 60 + 60 cells. **a**, *same*; grey names are undecidable. **b**, E against the common-direction (H-A) simulation range.

**Among those four, a median of 13% of the response belongs to the reagent.** The reagent share E/other is 0.7% for RPL29, whose guides are interchangeable, 5.6% for NDUFV2, 20.6% for CTBP1 and 30.9% for PDHA1, a median of 13.1%: roughly 87% gene and 13% guide, the range as telling as the median. The identical measurement on knockout in the same cells and laboratory, differing only in chemistry, gives 1.5%, and the external ECCITE-seq panel 1.9% (Figure 5). Over the twelve genes measured under both chemistries the median E is 0.083 against 0.025, paired Wilcoxon p = 0.0005; CTBP1 and PDHA1, the only two decidable in both arms, give 20.6% against 0.9% and 30.9% against 2.1% at matched precision. Knockout guides sit kilobases apart across exons rather than 30–50 bp at a promoter and still agree better, which is an independent argument against position as the cause.

![fig](fig/fig05_reagent_share.png)

**Figure 5.** Reagent share per gene and across panels: *same*, *other*, E and E/other for each decidable target, with CRISPRko and ECCITE-seq measured identically.

**It does not shrink with more cells.** Doubling the budget to 120 + 120 lowers the noise floor, as it must — CTBP1 0.341 to 0.219, PDHA1 0.443 to 0.288 — but leaves E where it was or larger, so the reagent share grows rather than falls: PDHA1 31% to 48%, the median over decidable targets 13% to 20% (Figure 6). This is what separates a reagent difference from a measurement limit, and our clearest evidence that the residual is not noise. Budget cuts the other way too: the frame-shift comparison is null at 60 cells but favours the near-identical guide in 7 of 7 genes at 120 (sign test p = 0.016). Agreement metrics are functions of cell count as much as of reagents.

![fig](fig/fig12_budget.png)

**Figure 6.** The same sixteen targets at two budgets. **a**, the within-guide floor *same* falls when cells double; dotted line, the decidability threshold. **b**, the excess E does not. **c**, the reagent share E/other therefore rises; blue, the four targets decidable at 60 + 60.

**Some responses belong to one guide.** At equal cell numbers, seven genes are quiet, five share a response across their guides, and in four a single guide carries one of its own — COTL1 g2, IFT25 g2, SH3KBP1 g3 and STK24 g2 (Figure 7). Control-versus-control finds no such case, so this is not an artefact of the test. In COTL1 three guides silence the gene, yet almost the whole response belongs to g2, which moves 53 genes (23 down, 30 up) against at most four for any sibling (Figure 8). This and the promoter matches below came out of inspecting the volcano plots, not a rule set in advance, so they are descriptive rather than tests.

![fig](fig/fig06_genes_moved.png)

**Figure 7.** Genes moved by each guide at equal cell number (Wilcoxon, BH q < 0.05, target excluded), knockdown beneath each count. Last column, the control-versus-control null.

![fig](fig/fig07_cotl1_private.png)

**Figure 8.** COTL1 at N = 795. Top, volcanoes per guide and the control null; rings mark promoters matching that guide with ≤2 (red) or 3 (pink) mismatches. Bottom, every gene passing q < 0.05 in any guide.

**Part of that private response is off-target silencing.** The probability that a guide represses a gene whose promoter nearly matches its spacer falls steeply with mismatch count (Table 1), and the two searches agree. Counting mismatches only in the 12-nucleotide seed next to the PAM [5] sharpens this to 15%, 1.4% and zero. Such sites occur among private decreases about five times more often than expected (11 against 2.2) and never among increases (0 against 3.1), the asymmetry a repressor should produce. COTL1 g2 is the clearest case: its two strongest private decreases, NR6A1 and TTLL12, both carry near-matching promoter sites and recur in three further captures.

**Table 1.** Share of genes silenced by a guide, by its best match in that gene's promoter. Search A: ≤3 mismatches within ±500 bp. Search B: ≤4 mismatches within ±1 kb, NGG sites only.

| Promoter site of the guide | Search A | Search B |
|---|---|---|
| 0–2 mismatches | 13/30 (43%) | 13/36 (36%) |
| same, the guide's own site excluded | — | 8/28 (29%) |
| 3 mismatches | 5/140 (3.6%) | 6/171 (3.5%) |
| 4 mismatches | — | 13/1,284 (1.0%) |
| no site | 0.4% | 0.4% |
| neighbour of the target (≤100 kb) | 16/128 (12.5%) | — |
| 0–2 mismatches, increase instead | — | 0/36 (0%) |

**Nothing we measured predicts which guide differs, and the reason is structural.** Nine chromatin and sequence features tested over all sixteen genes by exact within-gene permutation show no association with knockdown depth: smallest nominal p 0.202 for ATAC, every Holm-adjusted p 1.0, mean within-gene rank correlation for CTCF 0.000 (Figure 9). Distance to the transcription start and the designer's score likewise fail (ρ = −0.13 and −0.16, Holm p = 0.92), not for want of power: the test detects a planted within-gene correlation of 0.7 with probability 0.98. The deeper point is not statistical. Because a gene's four guides sit 30–50 bp apart, of 502 transcription factors profiled in K562 a **median of zero** differ in occupancy between them, and no gene has more than 11. There is no signal to find, at any sample size, for any assay coarser than the spacing between the guides. CTCF, the one feature with a published mechanism, illustrates it: a conservative peak falls in the window for only 4 of 16 genes, and ranking guides by the signal beneath the spacer gives a mean within-gene ρ of +0.41 over nine genes that fails correction (p = 0.033, 0.065 adjusted) and is nearly collinear with guide position in 6 of the 9.

![fig](fig/fig08_within_gene_features.png)

**Figure 9.** Within-gene feature tests: mean within-gene Spearman correlation with knockdown depth against the exact permutation null (grey band, central 95%).

**One positive signal, flagged as exploratory.** The number of enhancers linked to a target's promoter by ENCODE-rE2G [14] correlates with E across the sixteen genes: Spearman ρ = 0.621, p = 0.0103, strengthening to a partial ρ = 0.661, p = 0.0053 after controlling for within-guide repeatability and response magnitude, and below 0.05 in all sixteen leave-one-out subsamples (Figure 10). It is specific to the excess, uncorrelated with same (ρ = 0.048) and response norm (ρ = −0.042), and recomputing it against the independently measured E of the companion analysis gives ρ = 0.618, partial 0.650. The caveats belong in the same breath: n = 16, no correction for multiple testing, the conservative rE2G model weaker (ρ = 0.557), not monotone at the top — COTL1 has 17 linked enhancers (Figure 11) and an E of only 0.071 — and a binary split is not significant.

![fig](fig/fig10_enhancers_vs_E.png)

**Figure 10.** ENCODE-rE2G Extended enhancers linked to a target's promoter against the excess disagreement E. Exploratory, n = 16.

![fig](fig/fig11_cotl1_locus.png)

**Figure 11.** COTL1 over 10.5 Mb: ENCODE K562 DNase, H3K27ac and CTCF signal, the Hi-C contact domain, and the 17 linked rE2G-Extended enhancers, bar height proportional to link score. The four guides sit at the red mark.

**Pooling three guides to predict a fourth helps less than expected.** Combining three guides of a gene to predict the held-out fourth, at matched budget over all held-out guides and 20 cell splits per target, beats the best single guide in every split for only CTBP1 and PDHA1 — the two targets with the largest reagent share. By median it improves the direction of the predicted response in 7 of 16 genes and the magnitude in 14 of 16. Pooling buys accuracy of size reliably and of composition rarely: averaging suppresses amplitude noise but cannot recover a direction no single guide measured.

**Table 2.** Per-target decomposition at 60 + 60 cells, ordered by precision. The reagent share is given only for the four decidable targets (same ≤ 0.75).

| Target | Cells | same | other | E | Reagent share |
|---|---|---|---|---|---|
| CTBP1 | 3,606 | 0.341 | 0.430 | 0.088 | 20.6% |
| RPL29 | 2,685 | 0.405 | 0.408 | 0.003 | 0.7% |
| PDHA1 | 3,259 | 0.443 | 0.640 | 0.198 | 30.9% |
| NDUFV2 | 1,321 | 0.517 | 0.548 | 0.031 | 5.6% |
| MPG | 5,721 | 0.799 | 1.073 | 0.273 | — |
| STK24 | 4,115 | 0.811 | 0.981 | 0.171 | — |
| SPAG7 | 5,324 | 0.825 | 0.847 | 0.022 | — |
| SH3KBP1 | 5,839 | 0.876 | 1.010 | 0.134 | — |
| IFT25 | 3,191 | 0.882 | 0.936 | 0.054 | — |
| EPB41L2 | 5,803 | 0.901 | 1.049 | 0.149 | — |
| GNG5 | 6,441 | 0.935 | 1.013 | 0.077 | — |
| COTL1 | 5,265 | 0.939 | 1.009 | 0.071 | — |
| MGAT4B | 4,525 | 0.961 | 1.023 | 0.063 | — |
| ETHE1 | 5,261 | 0.970 | 1.016 | 0.047 | — |
| TMSB10 | 6,553 | 0.991 | 1.031 | 0.040 | — |
| TMED4 | 7,038 | 1.003 | 1.031 | 0.028 | — |

---

## Discussion

The result we would defend is the contrast, not the headline percentage. Thirteen percent sounds small, and would be easy to dismiss but for three things. Nothing we measured predicts it, so the reliable guide cannot be chosen in advance. It is not a dose effect: depth and composition are separate axes, and the pairs differing most in depth are not those differing most in response. And it grows rather than shrinks when cells are added, which is what distinguishes a reagent difference from a measurement limit.

Two findings pull against each other. A gene whose CRISPRi guides disagree is not a gene whose knockout guides disagree (Spearman −0.22, p = 0.48), and since the gene, its promoter and its enhancers are identical in both arms, whatever generates the disagreement is not a property of the gene. That sits awkwardly beside the enhancer correlation, which says a gene property predicts it. The knockout arm is small and the two are not reconciled; we report both and favour neither.

One candidate survives. Five of the sixteen targets sit within a kilobase of another gene's transcription start, and their guides silence that neighbour by very different amounts — 2.9 log2 for IFT25 and LRRC42 — with no relation to how hard each hits its own target, so each guide measures a different mixture of two knockdowns. This revises our earlier reading, which inferred from distance alone that such exposure is shared by all four guides and cancels. It is real label noise, not yet the explanation: across five genes it does not predict E.

Four limitations bound every statement above. Twelve of sixteen targets are undecidable at this budget, so the per-gene figures rest on four genes and the panel is too small for the enhancer result to carry weight. Resampled cells, splits and guides are not biological replicates: one culture, one timepoint, one laboratory. The four guides of a gene are not independent reagents, half the within-target pairs overlapping, so this design probably *understates* how far independent guides would disagree. And the day-14 object cannot test population structure — its three candidate columns carry one level or are confounded with guide identity by construction — leaving batch untestable rather than excluded.

The next steps follow. Ruling out the intrinsic-noise reading of the enhancer correlation needs only control-cell variance; separating neighbour silencing from reagent identity needs a panel chosen for isolated promoters. The modelling step this points toward is a location-scale model in which each guide's response is drawn with a within-gene variance set by the gene's regulatory architecture, so per-gene reliability becomes a weight on the training label.

---

## Conclusion

Guides of one gene are not replicates. They silence to different depths in 9 of 16 genes, and in 4 of 16 one guide carries a response its siblings do not. Where the response is strong enough to measure, a median of 13% of the between-guide distance is reagent rather than noise against 1.5% for knockout on the same cells, and that share grows with more cells. No feature predicts which guide will differ, and at a 30–50 bp spacing no assay could. Our recommendation is therefore not to select guides by genomic context, for which these data give no basis, but to report per-guide responses alongside the pooled label, annotate each gene with its within-guide repeatability, and flag the outlier guide rather than average it away.

---

## Author Contributions (CRediT)

**Leonid Klarov.** Conceptualization, Methodology, Software, Formal analysis (statistics), Investigation, Visualization, Writing – original draft.

**Niranjani Adikessavane.** Formal analysis (chromatin and CTCF), Investigation, Validation, Visualization (figures), Writing – original draft, Writing – review & editing.

The two authors submit separate individual reports; each wrote their own. Both prepared the presentation together.

## Use of AI tools

We used Claude Opus 5.5 to help write analysis code and ChatGPT to search for relevant literature, including recent papers. AI tools also helped draft and edit the report, prepare figures and check calculations.

## Data availability

Primary screen (Zenodo 21282294), additional captures (Zenodo 20722064) and Jiang et al. (Zenodo 10520190).

## Code availability

https://github.com/niranjani04/crispri-perturbseq-chromatin

The repository holds the frozen-representation export, the per-guide response and agreement pipelines, the chromatin feature extraction and the notebooks for the chromatin and CTCF analyses, with a pinned environment manifest. *Note for completeness: the guide-transfer and common-direction notebooks read precomputed run directories produced by a helper package that is not distributed with the repository, so those two steps cannot currently be re-executed from the deposited data alone, although their saved outputs were independently cross-checked to a maximum error of 3.8 × 10⁻¹⁵ over 896,000 comparisons.*

The companion half of the project, including the pooling comparison, the capture-to-capture checks and the day-7, day-10 and A549 captures, is maintained separately by L.K. at https://github.com/eizorerad/one-gene-four-guides, with a pinned Pixi environment and a single reproduction command.

## References

1. Drepanos, L. *et al.* Direct comparison of CRISPR knockout and interference with Perturb-seq. *bioRxiv* (2026). doi:10.64898/2026.07.04.736492
2. Dixit, A. *et al.* Perturb-Seq: dissecting molecular circuits with scalable single-cell RNA profiling of pooled genetic screens. *Cell* **167**, 1853–1866 (2016). doi:10.1016/j.cell.2016.11.038
3. Adamson, B. *et al.* A multiplexed single-cell CRISPR screening platform enables systematic dissection of the unfolded protein response. *Cell* **167**, 1867–1882 (2016). doi:10.1016/j.cell.2016.11.048
4. Gilbert, L. A. *et al.* Genome-scale CRISPR-mediated control of gene repression and activation. *Cell* **159**, 647–661 (2014). doi:10.1016/j.cell.2014.09.029
5. Hartman, A. *et al.* Systematic identification of seed-driven off-target effects in Perturb-seq experiments. *bioRxiv* (2026). doi:10.64898/2026.03.27.714658
6. Jiang, L. *et al.* Systematic reconstruction of molecular pathway signatures using scalable single-cell perturbation screens. *Nat. Cell Biol.* **27**, 505–517 (2025). doi:10.1038/s41556-025-01622-z
7. Jost, M. *et al.* Titrating gene expression using libraries of systematically attenuated CRISPR guide RNAs. *Nat. Biotechnol.* **38**, 355–364 (2020). doi:10.1038/s41587-019-0387-5
8. Liberzon, A. *et al.* The Molecular Signatures Database (MSigDB) hallmark gene set collection. *Cell Syst.* **1**, 417–425 (2015). doi:10.1016/j.cels.2015.12.004
9. Niu, Z. *et al.* PerturbPlan: an analytical framework for designing Perturb-seq experiments. *bioRxiv* (2026). doi:10.64898/2026.05.22.727199
10. Papalexi, E. *et al.* Characterizing the molecular regulation of inhibitory immune checkpoints with multimodal single-cell screens. *Nat. Genet.* **53**, 322–331 (2021). doi:10.1038/s41588-021-00778-2
11. Replogle, J. M. *et al.* Mapping information-rich genotype–phenotype landscapes with genome-scale Perturb-seq. *Cell* **185**, 2559–2575 (2022). doi:10.1016/j.cell.2022.05.013
12. Ahlmann-Eltze, C., Huber, W. & Anders, S. Deep-learning-based gene perturbation effect prediction does not yet outperform simple linear baselines. *Nat. Methods* **22**, 1657–1661 (2025). doi:10.1038/s41592-025-02772-6
13. ENCODE Project Consortium, Moore, J. E., Purcaro, M. J., Pratt, H. E. *et al.* Expanded encyclopaedias of DNA elements in the human and mouse genomes. *Nature* **583**, 699–710 (2020). doi:10.1038/s41586-020-2493-4
14. Gschwind, A. R. *et al.* An encyclopedia of human enhancer-gene regulatory interactions. *Nature* **657**, 179–190 (2026). doi:10.1038/s41586-026-10781-4
