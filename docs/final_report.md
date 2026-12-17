# One gene, four guides: how much of a CRISPRi Perturb-seq response belongs to the gene, and how much to the guide RNA?

**Leonid Klarov, Niranjani Adikessavane**

Mohamed bin Zayed University of Artificial Intelligence (MBZUAI), Abu Dhabi, UAE

CBIO7102 course project — final report

---

## Abstract

Perturb-seq screens pool the cells of several guide RNAs per gene into one "gene response", and these pooled profiles now train virtual-cell models. We asked how much of such a response is shared by all guides of a gene and how much belongs to one guide, judged not against zero but against how well a guide reproduces itself. Using a K562 day-14 CRISPRi screen of 16 genes × 4 guides, we built each guide's response as a 50-vector of Hallmark programme scores and defined the excess disagreement E as the distance between two guides minus that between two disjoint cell samples of one guide. Within a gene the four guides span a median of only 32.5 bp, yet in 9 of 16 genes they silence the target to measurably different depths, and in 4 of 16 one guide carries a response its siblings do not. Part of that private response is off-target silencing at promoters that nearly match the spacer. Among the four targets strong enough to estimate, a median of 13% of the between-guide distance is reagent rather than noise, against 1.5% for CRISPR knockout on the same genes and cells and 1.9% on an external ECCITE-seq panel, so the effect is specific to interference. Nine chromatin features tested by exact within-gene permutation, CTCF included, all fail to say which guide differs. A gene label built from one guide therefore carries a reagent component that is unpredictable in advance and does not shrink with more cells.

---

## Introduction

Perturb-seq silences one gene per cell and reads that cell's whole transcriptome [2, 3, 11]. In CRISPR interference, a catalytically dead Cas9 fused to a KRAB repressor is led to a gene's transcription start by a 20-nucleotide guide RNA, where it recruits KAP1 and SETDB1 and closes the chromatin [4]. Because any single guide may be weak or bind where it was not designed to, screens use several guides per gene and pool their cells into one profile. Those profiles now train models that predict perturbation effects, and the motivating observation for this project is that such models have not beaten simple additive linear baselines [12], which suggests the bottleneck may lie in the training data rather than the architecture.

Pooling assumes the guides are replicates, and we considered three ways that can fail (Figure 1). Under H-A all guides push the cell in one direction and differ only in amplitude, so pooling costs amplitude but not identity. Under H-B at least one guide adds a response of its own, for instance through an off-target site in another gene's promoter, so part of the labelled gene response belongs to the reagent. Under H-C there are too few cells and noise hides which of the two one is looking at. Unlike studies of guide concordance [1], seed-driven off-targets [5] or per-guide variability [9], we did not ask whether guides agree in absolute terms; we asked how far guides of one gene disagree *relative to how far one guide disagrees with itself*, because only that contrast separates a reagent difference from a measurement limit. The deliverable is a recommendation about how to build and annotate training data, not a biological claim about any one gene.

![fig](fig/fig01_hypotheses.png)

**Figure 1.** Each guide's response is a point in a 50-dimensional space of programme scores, with control cells at the origin. **a–c**, the three hypotheses. **d**, the yardstick: *same* (olive arc) is the cosine distance between two cell samples of one guide, *other* (teal arc) the distance to another guide of the same gene, and E = *other* − *same*.

---

## Methods

**Data.** We used the day-14 K562 CRISPRi capture of Drepanos et al. [1] (dCas9–ZIM3-KRAB), Zenodo record 21282294: 111,899 cells and 95 guide labels, of which 85 target a gene and 10 are intergenic controls contributing 15,188 cells. Sixteen targets carry four distinct spacers each; the rest carry three or one and were excluded from all four-guide analyses. We kept the authors' quality control and guide assignments, since raw guide counts are not distributed. For comparison we used the CRISPR knockout capture from the same deposit — same genes, cells and laboratory — and an external ECCITE-seq panel [6, 10] (Zenodo 10520190).

**The frozen representation.** Every comparison below runs on one representation specified in full, computed once and never retuned; we call it *frozen* because no threshold, gene filter, programme definition, control split or seed changed after results were seen, which is what makes numbers from different notebooks comparable. Appendix A gives it in full. In brief, counts are depth-normalised and log-transformed, a programme score is the mean of that value over the measurable members of one of the 50 MSigDB Hallmark sets [8] with the target gene removed, and a guide's response is the 50-vector of standardised effect sizes against control cells. As a check that the rebuild is sound rather than as a result, our per-guide fold changes were correlated with Drepanos et al.'s own published differential-expression table for the same cells (Zenodo 21136747), giving Pearson r = 0.910 over 1,000,026 spacer-by-gene pairs; and repeating the whole agreement measurement in four further programme spaces — Reactome, GO biological process, transcription-factor targets and random sets of matched size — reproduced the Hallmark values of E to within 2.9 × 10⁻⁷, so the choice of basis does not drive what follows.

**Target knockdown.** We report knockdown as log2 of the ratio of means, taking the mean of normalised expression *before* the logarithm, because most cells carry zero counts for a sparsely detected target and averaging logged values would be dominated by those zeros. Alongside each value we recorded the detection fraction, the share of a guide's cells with a non-zero target count. On this scale, 5% of control (log2 = −4.32) is the misassignment floor [7]: if a fraction f of a guide's labelled cells were never silenced, the measured mean cannot fall below f times control however complete the silencing, so differences below that line are not interpretable.

**Precision-relative disagreement.** This is the project's central measurement and its main development beyond the original plan. For each guide we drew 120 cells without replacement and split them into a 60-cell construction sample and a disjoint 60-cell reference, repeating this 100 times. Distance is d = 1 − cos θ, which measures *composition* and is blind to overall strength. We defined **same** as d within one guide, between its two cell samples; **other** as d between guides of the same gene; and **E = other − same**, the excess surviving once sampling noise is subtracted. Raw *other* confounds a reagent difference with how precisely each guide was measured, which is why we report E. A target is **decidable** if same ≤ 0.75, and the **reagent share** is E/other, the fraction of the between-guide distance that is not noise.

**Guide-level analyses.** Knockdown heterogeneity across a gene's four guides was tested with Cochran's Q, which asks whether four estimates are consistent with one true value given their standard errors; a non-significant Q is an absence of evidence, not evidence of equality. For the transcriptome, guides of one gene were subsampled to equal cell number and tested with a Wilcoxon test against depth-matched controls at Benjamini–Hochberg q < 0.05, with a control-versus-control comparison as a null; a gene moved by one guide only is called private. Off-target sites were sought by two independent searches of hg38 promoters for near-matches of every spacer, each with shuffled spacers as a null.

**Chromatin features.** We mapped all 95 spacers against GRCh38 (Ensembl 113) by exact matching with PAM checking, each mapping uniquely and NGG-adjacently, and for each guide extracted DNase, ATAC, H3K4me3, H3K27ac and CTCF signal from ENCODE K562 tracks [13], spacer GC, local GC over ±250 bp, CpG observed-over-expected, and offset from the design transcription start (Figure 2). Because the question is why the guides *of one gene* differ, every feature was tested by **exact within-gene permutation** over all 24 label permutations per gene, with Holm correction across features. Between-gene estimators do not answer it: an earlier random-intercept model appeared to show local GC predicting knockdown, but such a model blends within- and between-gene contrast and there is roughly seven times more GC variation between genes than within, so it was withdrawn.

![fig](fig/fig02_promoter_pdha1.png)

**Figure 2.** Promoter-scale view of one target, PDHA1, showing the chromatin evidence each guide is scored against: ENCODE K562 DNase, ATAC, H3K4me3, H3K27ac and CTCF signal, the cCRE class strip, and the four spacers with their offsets from the design transcription start and their knockdown depths. All four guides sit inside a single promoter-like element spanning 30 bp, yet their knockdown ranges from −3.59 to −2.09 log2.

**Software.** Analyses used Python 3.12 (pandas, numpy, scipy, statsmodels, pyranges, pyBigWig, pyfaidx), with R 4.3.3 to read the deposited objects. Every join between tables was made on the 20-nucleotide spacer, never on the g1–g4 label, because those labels are assigned by alphabetical spacer order within target, independently per modality.

---

## Results

**The four guides of a gene are neighbours, not independent probes.** Across the sixteen targets the median distance from a gene's first guide to its last is 32.5 bp; the widest set, COTL1, spans 189 bp. Of the 114 within-target pairs, 57 have overlapping protospacers and 11 are single-nucleotide frame shifts. PDHA1 in Figure 2 is typical: four guides inside one promoter-like element, within 30 bp of each other. This follows from a design programme that places guides just downstream of the transcription start, and it makes the disagreement below more surprising rather than less.

**Guides of one gene silence it to different depths.** In 9 of 16 genes the four guides differ by more than measurement noise, median spread 1.49 log2 over all sixteen (Figure 3). COTL1 is the clearest case: g1 leaves 77% of the transcript, a reduction of about a quarter, while its siblings leave 8% to 16%. The genes not called are not genes whose guides agree; they are genes we could not resolve. Detection of the target in control cells ranges from 2% to 82%, and every unresolved gene sits at the low end — SPAG7's guides span 2.74 log2, nearly sevenfold, and are still not called, because its target is seen in 2% of its cells.

![fig](fig/fig03_knockdown_per_guide.png)

**Figure 3.** Target knockdown per guide for all sixteen four-guide targets. Thin bars, 95% cell bootstrap; thick bars, guide cells only; lines above, guide pairs at the same genomic site. The dotted line is the 5% misassignment floor [7]. Labels beneath each gene give the Cochran's Q verdict.

**Precision is the binding constraint.** Measured against the within-guide floor, 12 of 16 targets have same > 0.75: two samples of one guide already point in almost unrelated directions (Figure 4, Table 2). These are undecidable at this budget, which is emphatically not evidence that their guides agree. Only CTBP1 (same 0.341), RPL29 (0.405), PDHA1 (0.443) and NDUFV2 (0.517) support a per-gene estimate.

![fig](fig/fig04_precision_excess.png)

**Figure 4.** Precision and excess for all sixteen targets at 60 + 60 cells. **a**, *same*, the disagreement between two cell samples of one guide; grey names are undecidable. **b**, E = *other* − *same* against the common-direction (H-A) simulation range.

**Among those four, a median of 13% of the response belongs to the reagent.** The reagent share E/other is 0.7% for RPL29, whose guides are effectively interchangeable, 5.6% for NDUFV2, 20.6% for CTBP1 and 30.9% for PDHA1, a median of 13.1%, so the split is roughly 87% gene and 13% guide, the range across genes doing as much work as the median. The identical measurement applied to CRISPR knockout on the same genes, cells and laboratory — differing only in perturbation chemistry — gives 1.5%, and the external ECCITE-seq panel 1.9% (Figure 5). This comparison was not in the original plan and is the project's strongest evidence, because it converts "guides differ" into "something about CRISPR interference specifically makes guides differ", as one would expect of a reagent that acts by occupancy at a promoter rather than by cutting.

![fig](fig/fig05_reagent_share.png)

**Figure 5.** Reagent share per gene and across panels. For each decidable target, *same*, *other*, the excess E and the share E/other, with the CRISPRko and ECCITE-seq panels measured identically.

**Some responses belong to one guide.** At equal cell numbers, seven genes are quiet, five share a response across their guides, and in four a single guide carries a response of its own — COTL1 g2, IFT25 g2, SH3KBP1 g3 and STK24 g2 (Figure 6). The control-versus-control comparison finds no such case, so the asymmetry is not an artefact of the test. In COTL1, three guides silence the gene substantially, yet almost the whole response belongs to g2, which moves 53 genes (23 down, 30 up) while its siblings move at most four (Figure 7).

![fig](fig/fig06_genes_moved.png)

**Figure 6.** Genes moved by each guide at equal cell number (Wilcoxon, BH q < 0.05, target excluded), with each guide's knockdown beneath the count. The last column is the control-versus-control null, which is zero everywhere.

![fig](fig/fig07_cotl1_private.png)

**Figure 7.** COTL1, per-guide response at N = 795. Top, volcanoes for the four guides and the control-versus-control null; rings mark genes whose promoter carries a site matching this guide with ≤2 (red) or 3 (pink) mismatches. Bottom, every gene passing q < 0.05 in at least one guide. The response is almost entirely g2's.

**Part of that private response is off-target silencing.** The probability that a guide represses a gene whose promoter carries a near-match to its spacer falls steeply with mismatch count (Table 1); the two searches agree closely and we report both. Restricting mismatches to the 12-nucleotide seed next to the PAM [5] sharpens this to 15%, 1.4% and zero. Such sites occur among private decreases about five times more often than expected (11 against 2.2) and never among increases (0 against 3.1), the asymmetry a repressor should produce. The clearest case is COTL1 g2, whose two most significant private decreases, NR6A1 and TTLL12, both carry near-matching promoter sites and recur in three further captures. The residual response of STK24 g2 matches the knockdown signature of its own off-target gene ZFC3H1 in the reference screen [11].

**Table 1.** Share of genes silenced by a guide, by the guide's best match in that gene's promoter. Search A: ≤3 mismatches within ±500 bp. Search B: an independent scan, ≤4 mismatches within ±1 kb, NGG sites only.

| Promoter site of the guide | Search A | Search B |
|---|---|---|
| 0–2 mismatches | 13/30 (43%) | 13/36 (36%) |
| same, the guide's own site excluded | — | 8/28 (29%) |
| 3 mismatches | 5/140 (3.6%) | 6/171 (3.5%) |
| 4 mismatches | — | 13/1,284 (1.0%) |
| no site | 0.4% | 0.4% |
| neighbour of the target (≤100 kb) | 16/128 (12.5%) | — |
| 0–2 mismatches, increase instead | — | 0/36 (0%) |

**Nothing we measured predicts which guide differs.** Nine chromatin and sequence features tested by exact within-gene permutation gave no evidence of association with knockdown depth: the smallest nominal p was 0.202 for ATAC, every Holm-adjusted p was 1.0, and the mean within-gene rank correlation for CTCF was 0.000 (Figure 8). Distance to the transcription start and the designer's own score likewise fail (ρ = −0.13 and −0.16, Holm p = 0.92), not for want of power, since the same test detects a planted within-gene correlation of 0.7 with probability 0.98. CTCF deserves separate mention as the one feature with a published mechanism behind it. A conservative CTCF peak falls in the mapping window for only 4 of 16 genes, and a spacer lies inside a called CTCF region for only 4 guides of 64, all at EPB41L2 — yet CTCF is not rare nearby, with 2 to 15 regions within ±100 kb of every target. It is simply not where the guides sit. Ranking a gene's four guides by the continuous CTCF signal beneath the spacer gives a mean within-gene correlation with knockdown of ρ = +0.41 over the nine qualifying genes (Figure 9), nominal p = 0.033, becoming 0.065 after correction for the two pre-specified tests and so missing our threshold. Even that hint is uninterpretable, because in 6 of those 9 genes the CTCF signal under a guide is nearly the same variable as its position, |ρ| ≥ 0.77. No guide disrupts CTCF itself either: across three readouts — CTCF mRNA, the shift in its known targets, and resemblance to a published CTCF knockdown — none of the 64 guides stands out from 64 control groups analysed identically, though CTCF mRNA is seen in only 16% of cells, so "not seen" is not "not there".

![fig](fig/fig08_within_gene_features.png)

**Figure 8.** Within-gene feature tests. Mean within-gene Spearman correlation between each chromatin or sequence feature and knockdown depth, against the exact permutation null over all 24 label permutations per gene (grey band, central 95%). No feature leaves the band.

![fig](fig/fig09_ctcf_within_gene.png)

**Figure 9.** CTCF signal beneath each guide against that guide's knockdown depth, one panel per gene, four guides each. Axis ranges differ between panels; a narrow range means a small spread.

**One positive signal, flagged as exploratory.** The number of enhancers linked to a target's promoter by ENCODE-rE2G [14] correlates with E across the sixteen genes: Spearman ρ = 0.621, p = 0.0103, strengthening to a partial ρ = 0.661, p = 0.0053 after controlling for within-guide repeatability and response magnitude, and below 0.05 in all sixteen leave-one-out subsamples (Figure 10). It is specific to the excess, uncorrelated with same (ρ = 0.048) and response norm (ρ = −0.042), and the conservative rE2G model agrees more weakly (ρ = 0.557, partial 0.641). The caveats belong in the same breath: n = 16, no multiple-testing correction, not monotone at the top — COTL1 has 17 linked enhancers (Figure 11) and an E of only 0.071 — and a binary split is not significant. The duller reading, that enhancer-rich promoters belong to genes intrinsically noisier from cell to cell, is excluded by nothing we did.

![fig](fig/fig10_enhancers_vs_E.png)

**Figure 10.** ENCODE-rE2G Extended enhancers linked to a target's promoter against the excess disagreement E, across the sixteen four-guide targets. Exploratory, n = 16.

![fig](fig/fig11_cotl1_locus.png)

**Figure 11.** Locus-scale view of COTL1, the panel's enhancer-richest target, over 10.5 Mb: ENCODE K562 DNase, H3K27ac and CTCF signal, the Hi-C contact domain containing the promoter, and the 17 rE2G-Extended enhancers linked to the gene, with bar height proportional to link score. All four guides sit at the red mark on the promoter.

**Table 2.** Per-target decomposition at 60 + 60 cells, ordered by precision. *same* is the disagreement between two cell samples of one guide, *other* between two guides of the gene, E their difference. The reagent share is given only for the four decidable targets (same ≤ 0.75).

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

The result we would defend is the contrast, not the headline percentage. Thirteen percent sounds small, and would be easy to dismiss but for three properties. Nothing we measured predicts it, so the reliable guide cannot be chosen in advance. It is not a dose effect: depth and response composition are separate axes, and the pairs differing most in depth are not those differing most in response. And it does not shrink with more cells, because it is not noise — that is what subtracting the within-guide floor establishes. For a label built from one guide, it is a floor on the error.

Four limitations bound every statement above. Twelve of sixteen targets are undecidable at this budget, so the per-gene figures rest on four genes, and the panel is too small for the enhancer result to carry weight. Resampled cells, splits and guides are not biological replicates: one culture, one timepoint, one laboratory. The four guides of a gene are not independent reagents — half the within-target pairs overlap in sequence — so this design probably *understates* how far independent guides would disagree. And the day-14 object carries too little metadata to test population structure, which makes batch an untestable rather than an excluded explanation.

The next steps follow. Ruling out the intrinsic-noise reading of the enhancer correlation needs only control-cell variance; testing population structure needs the day-7 and day-10 captures, already public. The modelling step the project points toward is a location-scale model in which each guide's response is drawn with a within-gene variance that is itself a function of the gene's regulatory architecture (Figure A1), so per-gene reliability becomes a weight on the training label.

---

## Conclusion

Guides of one gene are not replicates. They silence to different depths in 9 of 16 genes, and in 4 of 16 one guide carries a response its siblings do not, part of it off-target silencing at near-matching promoters. Where the response is strong enough to measure, a median of 13% of the between-guide distance is reagent rather than noise, against 1.5% for knockout and 1.9% on an external panel. No feature we tested predicts which guide will differ. Our recommendation for building training data is therefore not to select guides by genomic context, for which these data give no basis, but to report per-guide responses alongside the pooled label, annotate each gene with its within-guide repeatability, and flag the outlier guide rather than averaging it away.

---

## Appendix A. The frozen representation, in full

Normalisation: y = log(1 + 10⁴·x/L), with L the cell's UMI sum over all 30,282 genes of the counts layer, not over the genes used downstream. Gene filter: a gene is kept if detected in at least 1% of calibration control cells. Programmes: the 50 MSigDB Hallmark sets, release 2025.1.Hs; a cell's programme score is the mean of y over that programme's measured members, target gene removed; a programme is kept if 10 members remain and the calibration control SD is non-zero. Per-programme response: z = (mean perturbation − mean control) / SD calibration, in control-cell SD units, not a z-test. Control pools: the intergenic control cells are split into three disjoint pools — calibration, fixing measurable genes, SDs and thresholds; construction, the baseline for building responses; evaluation, for assessing them — stratified within each of the ten control guides so every pool carries the same guide composition. Seed 20260930 fixes the R partition and the NumPy resampling stream. One partition served every comparison in both modalities, and nothing here changed after results were seen.

![fig](fig/figA1_pdha1_architecture.png)

**Figure A1.** PDHA1, the panel's clearest counterexample to the enhancer reading. **a**, one rE2G enhancer within ±130 kb of the promoter. **b**, the same locus folded: no insulated domain and no other gene's transcription start within 1 kb. **c**, the promoter magnified roughly 400×: all four guides inside one promoter-like element spanning 30 bp, one CpG island, one DNase peak — and knockdown still ranging over 2.8-fold. PDHA1 has almost no regulatory architecture and the second-highest E of the sixteen.

---

## Author Contributions (CRediT)

**Leonid Klarov.** Conceptualization, Methodology, Software, Formal analysis (statistics), Visualization, Writing – original draft.

**Niranjani Adikessavane.** Formal analysis (chromatin and CTCF), Validation, Visualization (figures).

Both authors prepared the presentation together.

## Use of AI tools

We used Claude Opus 5.5 to help write analysis code and ChatGPT to search for relevant literature, including recent papers. AI tools also helped draft and edit the report, prepare figures and check calculations.

## Data availability

Primary screen (Zenodo 21282294), additional captures (Zenodo 20722064) and Jiang et al. (Zenodo 10520190).

## Code availability

https://github.com/niranjani04/crispri-perturbseq-chromatin

The repository holds the frozen-representation export, the per-guide response and agreement pipelines, the chromatin feature extraction and the notebooks for the chromatin and CTCF analyses, with a pinned environment manifest. *Note for completeness: the guide-transfer and common-direction notebooks read precomputed run directories produced by a helper package that is not distributed with the repository, so those two steps cannot currently be re-executed from the deposited data alone, although their saved outputs were independently cross-checked to a maximum error of 3.8 × 10⁻¹⁵ over 896,000 comparisons.*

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
13. ENCODE Project Consortium. An integrated encyclopedia of DNA elements in the human genome. *Nature* **489**, 57–74 (2012). doi:10.1038/nature11247
14. Gschwind, A. R. *et al.* An encyclopedia of human enhancer-gene regulatory interactions. *Nature* **657**, 179–190 (2026). doi:10.1038/s41586-026-10781-4
