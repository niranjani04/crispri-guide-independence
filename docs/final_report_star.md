# One gene, four guides: how much of a CRISPRi Perturb-seq response belongs to the gene, and how much to the guide RNA?

**Leonid Klarov, Niranjani Adikessavane**

Mohamed bin Zayed University of Artificial Intelligence (MBZUAI), Abu Dhabi, UAE

CBIO7102 course project — final report (STAR Methods format)

---

## Summary

Perturb-seq screens use several guide RNAs per gene and pool their cells into one gene-level profile, and those profiles now train models that predict what a perturbation does to a cell. We asked how much of a pooled profile is shared by all four guides of a gene, and how much belongs to one guide alone. The comparison that matters is not against zero. It is against how well a single guide reproduces itself when its cells are split in two.

We worked with a K562 day-14 CRISPRi screen of 16 genes, four guides each. Each guide's response is a 50-vector of Hallmark programme scores, and E is the distance between two guides of a gene minus that between two disjoint cell samples of one guide.

The four guides of a gene sit a median of 32.5 bp apart. Even so, in 9 of 16 genes they silence the target to different depths, and in 4 of 16 one guide produces a response the other three do not. Some of that is off-target silencing at promoters that nearly match the spacer. Four targets were strong enough to decompose; in those, a median of 13% of the between-guide distance is reagent rather than sampling noise. Run the same measurement on CRISPR knockout in the same cells and you get 1.5%; on an outside ECCITE-seq panel, 1.9%. Nine chromatin and sequence features, tested over all sixteen genes, CTCF included, fail to predict which guide will be the odd one out.

---

## Introduction

Perturb-seq silences one gene per cell and sequences that cell's transcriptome [2, 3, 11]. In CRISPR interference a dead Cas9 carrying a KRAB domain is brought to a transcription start site by a 20-nucleotide guide, where it recruits KAP1 and SETDB1 and closes the chromatin [4]. Any one guide can be weak, or can sit somewhere it was not designed for, so screens use several guides per gene and pool the cells into one profile.

Those profiles have become training data. Deep models built on them still do not beat simple additive linear baselines [12], which points at the data rather than the architecture. Hence the question: if the label says "this is what happens when you silence gene X", how much of it is gene X?

Pooling treats the guides as replicates. Figure 1 shows three ways that can go wrong. In H-A every guide pushes the cell along one axis and they differ only in how far, so pooling loses amplitude and keeps direction. In H-B at least one guide carries a response of its own, perhaps through an off-target site in another promoter, so part of the gene label belongs to the reagent. In H-C there are too few cells to tell the two apart.

Guide concordance [1], seed-driven off-targets [5] and per-guide variability [9] have been looked at before. Our question is narrower: how far do two guides of one gene drift apart *relative to how far one guide drifts from itself*? Only that ratio separates a reagent difference from a measurement limit. What we want out of it is advice on building training data, not a claim about these sixteen genes.

![fig](fig/fig01_hypotheses.png)

**Figure 1.** A guide's response as a point in the 50-dimensional programme space, controls at the origin. **a–c**, the three hypotheses. **d**, the yardstick: *same* (olive) within one guide, *other* (teal) between guides, E = *other* − *same*.

---

## Results

### The four guides of a gene are neighbours

The design programme places guides in a narrow window just downstream of the transcription start, and it shows. Across the sixteen targets the first and last guide of a gene are a median of 32.5 bp apart; COTL1 is widest at 189 bp between the midpoints of its outermost protospacers; measured between their offsets from the design transcription start it is 203 bp. Of 114 within-target pairs, 57 overlap in sequence and 11 are single-base frame shifts. PDHA1 is typical: four guides inside one promoter-like element, 30 bp end to end (Figure 2). Guides this close are not independent probes, which makes everything below harder to explain away.

### Guides of one gene silence it to different depths

In 9 of 16 genes the four guides differ by more than measurement noise. The median spread over all sixteen is 1.49 log2 (Figure 3). COTL1 shows it plainly. Its g1 leaves 76% of the transcript, a cut of about a quarter, while its three siblings leave between 8% and 16%.

The genes that are not called are not genes whose guides agree. They are genes we could not resolve. Target detection in control cells runs from 2% to 82%, and every unresolved gene sits at the bottom of that range. SPAG7's guides span 2.74 log2, close to sevenfold, and still miss the threshold, because its target shows up in 2% of cells.

### Precision is the binding constraint

Twelve of sixteen targets have *same* above 0.75 (Figure 4, Table 2). At that level two samples of one guide already point in close to unrelated directions, so the gene cannot be decided at this budget. That is a statement about the measurement, not the guides. The count belongs to this capture and control pool: against a control set mixing in knockout controls from a separate day-14 library, no target clears 0.75 (9 of 15 weakly repeatable on day 7, 8 of 15 on day 10). Four targets clear the bar: CTBP1 at 0.341, RPL29 at 0.405, PDHA1 at 0.443, NDUFV2 at 0.517.

### In those four, a median of 13% of the response belongs to the reagent

The reagent share E/other is 0.7% for RPL29, whose guides are effectively interchangeable, 5.6% for NDUFV2, 20.6% for CTBP1 and 30.9% for PDHA1. The median is 13.1%, so roughly 87% gene and 13% guide, with the spread across genes carrying as much information as the midpoint.

Then we ran the identical measurement on CRISPR knockout in the same genes, cells and laboratory, changing only the perturbation chemistry. It gives 1.5%. An outside ECCITE-seq panel gives 1.9% (Figure 5). This was not in the original plan and it is the strongest thing in the project, because it turns "guides differ" into "guides differ under interference specifically". A reagent that works by sitting on a promoter has more ways to differ than one that cuts.

### Some responses belong to one guide

Hold cell number equal across a gene's guides and seven genes turn out quiet, five share a response, and four have one guide carrying a response of its own: COTL1 g2, IFT25 g2, SH3KBP1 g3, STK24 g2 (Figure 6). Control cells against control cells produce no such case, so this is not the test misbehaving. Which guides these are, and the promoter matches below, came out of looking at the volcano plots, not a rule set in advance. COTL1 is the extreme: three of its guides silence the gene, yet g2 accounts for nearly the whole response, moving 53 genes against at most four for any sibling (Figure 7).

### Part of that private response is off-target silencing

A guide represses a gene whose promoter nearly matches its spacer far more often than chance, and the probability drops steeply as mismatches accumulate (Table 1); the two searches agree closely. Counting mismatches only in the 12-nucleotide seed next to the PAM [5] sharpens it to 15%, 1.4% and zero.

These sites turn up among private decreases about five times more often than expected, 11 against 2.2, and never among increases, 0 against 3.1, which is how a repressor should behave. COTL1 g2 is the clean example: its two strongest private decreases, NR6A1 and TTLL12, both carry near-matching promoter sites and both recur in three further captures. What remains of STK24 g2's response matches the knockdown signature of ZFC3H1, one of its own off-target genes, in the reference screen [11].

### Nothing we measured predicts which guide differs

Nine chromatin and sequence features went through exact within-gene permutation; none is associated with knockdown depth. The smallest nominal p is 0.202, for ATAC; every Holm-adjusted p is 1.0; the mean within-gene rank correlation for CTCF is 0.000 (Figure 8). Distance to the transcription start and the designer's score fail too, at ρ = −0.13 and −0.16, Holm p = 0.92. The test is not underpowered: plant a within-gene correlation of 0.7 and it finds it 98% of the time.

CTCF gets its own paragraph: it was the one feature with a published mechanism. A conservative CTCF peak falls in the mapping window for 4 of 16 genes, and only 4 guides of 64 sit inside a called CTCF region, all at EPB41L2. CTCF is not scarce nearby, with 2 to 15 regions within ±100 kb of every target. It is just not where the guides land. Ranking a gene's four guides by the CTCF signal under the spacer gives a mean within-gene correlation with knockdown of ρ = +0.41 across the nine qualifying genes (Figure 9). Nominal p is 0.033, which becomes 0.065 once corrected for the two tests we specified beforehand, so it misses our threshold. The hint would be hard to read anyway: in 6 of those 9 genes the CTCF signal under a guide is almost the same variable as its position, |ρ| ≥ 0.77.

No guide disrupts CTCF itself either. Across three readouts — CTCF mRNA, the shift in its known targets, resemblance to a published CTCF knockdown — none of the 64 guides separates from 64 control groups run the same way. CTCF mRNA shows up in 16% of cells, so this is a weak "not seen", not a strong "not there".

### One positive signal, flagged as exploratory

Genes with more enhancers linked to their promoter by ENCODE-rE2G [14] have guides that agree less. Spearman ρ = 0.621, p = 0.0103 across the sixteen genes; partial ρ = 0.661, p = 0.0053 once within-guide repeatability and response magnitude are controlled for; below 0.05 in all sixteen leave-one-out subsamples (Figure 10). The association is with the excess rather than the measurement: ρ with *same* is 0.048, with response norm −0.042. The conservative rE2G model gives a weaker version, ρ = 0.557, partial 0.641.

The caveats go in the same breath. Sixteen genes. No multiple-testing correction across these correlations. Not monotone at the top, since COTL1 carries 17 linked enhancers (Figure 11) and an E of 0.071. A binary split is not significant. And the dull explanation, that enhancer-rich promoters belong to genes noisier cell to cell for reasons unrelated to guides, is ruled out by nothing we did.

---

## Discussion

What we would defend is the contrast, not the 13%. Thirteen percent is small and easy to wave away, except for three things. Nothing we measured predicts it, so you cannot pick the reliable guide in advance. It is not a dose effect: depth and response composition move on separate axes, and the pairs differing most in depth are not those differing most in response. And it does not shrink as you add cells, because it is not noise; subtracting the within-guide floor establishes that. For a label built from one guide it sets a floor on the error.

Four limits bound all of this. Twelve of sixteen targets cannot be decided at this budget, so the per-gene numbers rest on four genes, and the panel is far too small for the enhancer result to bear weight. Resampled cells, splits and guides are not biological replicates: one culture, one timepoint, one laboratory. The four guides of a gene were never independent reagents, since half the within-target pairs overlap, which probably means this design *understates* how far independent guides would drift. And the day-14 object carries too little metadata to test population structure, so batch is untested rather than excluded.

The next steps come out of those limits. Ruling out the intrinsic-noise reading of the enhancer result needs only control-cell variance. Testing population structure needs the day-7 and day-10 captures, already public and already used here for repeatability, not for batch. The modelling this points toward is a location-scale model where each guide's response is drawn with a within-gene variance that depends on the gene's regulatory architecture, so per-gene reliability becomes a weight on the training label.

---

## Conclusion

Guides of one gene are not replicates. They silence to different depths in 9 of 16 genes. In 4 of 16 one guide carries a response the others do not, part of it off-target silencing at near-matching promoters. Where the response is strong enough to measure, a median of 13% of the between-guide distance is reagent rather than noise, against 1.5% for knockout and 1.9% on an outside panel. Nothing we tested predicts which guide differs.

So the recommendation is not to pick guides by genomic context, for which these data give no basis. It is to publish per-guide responses next to the pooled label, annotate each gene with its within-guide repeatability, and flag the outlier guide instead of averaging it away.

---

## STAR Methods

### Key resources table

| Resource | Source | Identifier |
|---|---|---|
| **Deposited data** | | |
| K562 day-14 CRISPRi Perturb-seq | Drepanos et al. [1] | Zenodo 21282294 |
| K562 day-14 CRISPRko Perturb-seq | Drepanos et al. [1] | Zenodo 21282294 |
| Authors' SCEPTRE differential expression | Drepanos et al. | Zenodo 21136747 |
| Additional K562 captures, days 7 and 10 | Drepanos et al. [1] | Zenodo 20722064 |
| ECCITE-seq perturbation panel | Jiang et al. [6] | Zenodo 10520190 |
| **Chromatin tracks, ENCODE K562** | | |
| ATAC-seq, signal p-value | ENCODE [13] | ENCFF357GNC |
| DNase-seq, signal and peaks | ENCODE [13] | ENCFF413AHU, ENCFF821KDJ |
| H3K4me3, signal and peaks | ENCODE [13] | ENCFF405ZDL, ENCFF616DLO |
| H3K27ac, signal and peaks | ENCODE [13] | ENCFF465GBD, ENCFF038DDS |
| CTCF, signal and IDR peaks | ENCODE [13] | ENCFF336UPT, ENCFF396BZQ |
| cCRE registry | ENCODE [13] | ENCFF464BRU |
| ENCODE-rE2G links, standard | Gschwind et al. [14] | ENCFF970QAX, ENCFF976OKL |
| ENCODE-rE2G Extended links | Gschwind et al. [14] | ENCFF269DKY |
| Intact Hi-C, domains and loops | ENCODE [13] | ENCFF126GED, ENCFF256ZMD |
| **Other** | | |
| Human genome GRCh38, Ensembl 113 | Ensembl | FASTA and GTF, release 113 |
| MSigDB Hallmark gene sets | Liberzon et al. [8] | h.all.v2025.1.Hs.symbols.gmt |
| **Software and algorithms** | | |
| Analysis code for this study | This study | github.com/niranjani04/crispri-perturbseq-chromatin |
| Statistical pipeline, companion repository | This study | github.com/eizorerad/one-gene-four-guides |
| Python 3.12.3 | — | `requirements.txt`, 132 pinned packages |
| R 4.3.3, `Matrix` only | — | reads `.Rds` through stored attributes |

### Resource availability

**Lead contact.** Niranjani Adikessavane.

**Materials availability.** No new reagents were generated.

**Data and code availability.** All primary data are public and listed above. All analysis code is at https://github.com/niranjani04/crispri-perturbseq-chromatin, with a pinned environment manifest, a download script covering every input, and the chromatin and CTCF notebooks. Two steps cannot currently be re-run from the deposited data alone: the guide-transfer and common-direction notebooks read precomputed run directories written by a helper package not distributed with the repository. Their saved outputs were cross-checked independently to a maximum error of 3.8 × 10⁻¹⁵ over 896,000 comparisons. The statistical half of the project is maintained separately by L.K. at https://github.com/eizorerad/one-gene-four-guides.

### Method details

**Dataset.** The day-14 K562 CRISPRi capture of Drepanos et al. [1], dCas9–ZIM3-KRAB, holds 111,899 cells and 95 guide labels: 85 target a gene, 10 are intergenic controls covering 15,188 cells. Sixteen targets carry four distinct spacers; the rest carry three or one and were dropped from the four-guide analyses. We kept the authors' quality control and guide assignments, since raw guide counts are not distributed. The CRISPRko capture from the same deposit and the ECCITE-seq panel [6, 10] were processed identically.

**Normalisation and representation.** For each cell, y = log(1 + 10⁴·x/L), with x a gene's UMI count and L that cell's total count over all 30,282 genes of the counts layer. A gene is retained if it is detected in at least 1% of calibration control cells. A programme score is the mean of y over the measured members of one of the 50 MSigDB Hallmark sets [8], with the target gene removed so that the knockdown cannot enter its own readout; a programme is kept if 10 members remain and the calibration control standard deviation is non-zero. A guide's response is the 50-vector z = (mean perturbation − mean control) / SD calibration, an effect size in control-cell standard deviation units.

**Control pools.** Intergenic control cells were split into three disjoint pools: calibration, fixing the measurable genes, standard deviations and thresholds; construction, the baseline for building responses; evaluation, the baseline for assessing them. The split is stratified within each of the ten control guides, so each pool carries the same guide composition. Seed 20260930 fixes both the R partition and the NumPy resampling stream. One partition served every comparison in both modalities.

This representation was specified in full, computed once and never retuned: no threshold, filter, programme definition, control split or seed changed after results were seen.

**Genome mapping and chromatin features.** All 95 spacers were mapped against GRCh38, Ensembl 113, by exact matching with PAM checking; each maps uniquely and NGG-adjacently. For each guide we extracted DNase, ATAC, H3K4me3, H3K27ac and CTCF signal from the ENCODE K562 tracks above [13], plus spacer GC, local GC over ±250 bp, CpG observed-over-expected, and offset from the design transcription start (Figure 2). Joins between tables were made on the 20-nucleotide spacer, never on the g1–g4 label, since those labels are assigned by alphabetical spacer order within target and independently per modality.

![fig](fig/fig02_promoter_pdha1.png)

**Figure 2.** Promoter-scale view of PDHA1: ENCODE K562 DNase, ATAC, H3K4me3, H3K27ac and CTCF signal, the cCRE class strip, and the four spacers with their offsets and knockdown depths.

### Quantification and statistical analysis

**Target knockdown.** Knockdown is log2 of the ratio of means, taking the mean of normalised expression *before* the logarithm. Most cells carry zero counts for a sparsely detected target, and averaging logged values would be dominated by those zeros. The detection fraction, the share of a guide's cells with a non-zero target count, is recorded alongside every value. On this scale 5% of control, log2 = −4.32, is the misassignment floor [7]: if a fraction f of labelled cells were never silenced, the mean cannot drop below f times control however complete the silencing, so differences below that line carry no information.

**Precision-relative disagreement.** For each guide, 120 cells were drawn without replacement and split into a 60-cell construction sample and a disjoint 60-cell reference, repeated 100 times. Distance is d = 1 − cos θ, which reads composition and ignores strength. *same* is d within one guide, between its two cell samples; *other* is d between two guides of the same gene; E = *other* − *same*. Raw *other* mixes a reagent difference with how precisely each guide was measured, which is why E is reported. A target is decidable if *same* ≤ 0.75, and the reagent share is E/other.

**Heterogeneity and private responses.** Knockdown heterogeneity across a gene's four guides was tested with Cochran's Q, which asks whether four estimates are consistent with one true value given their standard errors; a non-significant Q is absence of evidence, not evidence of equality. For transcriptome tests, guides of a gene were subsampled to equal cell number and tested with a Wilcoxon test against depth-matched controls at Benjamini–Hochberg q < 0.05, with control cells against control cells as a null. A gene moved by one guide only is called private.

**Off-target search.** Two independent searches scanned hg38 promoters for near-matches to every spacer, each with shuffled spacers as a null. Search A allowed ≤3 mismatches within ±500 bp of a transcription start; search B allowed ≤4 within ±1 kb, NGG sites only.

**Within-gene feature tests.** The question is why the guides *of one gene* differ, so every feature was tested by exact within-gene permutation over all 24 label permutations per gene, with Holm correction across features. Between-gene estimators do not answer it. An earlier random-intercept model appeared to show local GC predicting knockdown, but such a model blends within- and between-gene contrast, and there is roughly seven times more GC variation between genes than within. That result was withdrawn.

**Validity checks.** Per-guide fold changes were correlated against Drepanos et al.'s published differential-expression table for the same cells (Zenodo 21136747): Pearson r = 0.910 over 1,000,026 spacer-by-gene pairs. Repeating the agreement measurement in four further programme spaces (Reactome, GO biological process, transcription-factor targets, random sets of matched size) reproduced the Hallmark values of E to within 2.9 × 10⁻⁷.

---

## Figures and tables

![fig](fig/fig03_knockdown_per_guide.png)

**Figure 3.** Target knockdown per guide, sixteen targets. Thin bars, 95% cell bootstrap; thick bars, guide cells only; lines above, same-site pairs; dotted line, the 5% misassignment floor [7]. Labels give the Cochran's Q verdict.

![fig](fig/fig04_precision_excess.png)

**Figure 4.** Precision and excess at 60 + 60 cells. **a**, *same*; grey names are undecidable. **b**, E against the common-direction (H-A) simulation range.

![fig](fig/fig05_reagent_share.png)

**Figure 5.** Reagent share per gene and across panels: *same*, *other*, E and E/other for each decidable target, with CRISPRko and ECCITE-seq measured identically.

![fig](fig/fig06_genes_moved.png)

**Figure 6.** Genes moved by each guide at equal cell number (Wilcoxon, BH q < 0.05, target excluded), knockdown beneath each count. Last column, the control-versus-control null.

![fig](fig/fig07_cotl1_private.png)

**Figure 7.** COTL1 at N = 795. Top, volcanoes per guide and the control null; rings mark promoters matching that guide with ≤2 (red) or 3 (pink) mismatches. Bottom, every gene passing q < 0.05 in any guide.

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

![fig](fig/fig08_within_gene_features.png)

**Figure 8.** Within-gene feature tests: mean within-gene Spearman correlation with knockdown depth against the exact permutation null (grey band, central 95%).

![fig](fig/fig09_ctcf_within_gene.png)

**Figure 9.** CTCF signal beneath each guide against its knockdown depth, one panel per gene. Axis ranges differ between panels.

![fig](fig/fig10_enhancers_vs_E.png)

**Figure 10.** ENCODE-rE2G Extended enhancers linked to a target's promoter against the excess disagreement E. Exploratory, n = 16.

![fig](fig/fig11_cotl1_locus.png)

**Figure 11.** COTL1 over 10.5 Mb: ENCODE K562 DNase, H3K27ac and CTCF signal, the Hi-C contact domain, and the 17 linked rE2G-Extended enhancers, bar height proportional to link score. The four guides sit at the red mark.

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

![fig](fig/figA1_pdha1_architecture.png)

**Figure S1.** PDHA1, the clearest counterexample to the enhancer reading. **a**, one rE2G enhancer within ±130 kb. **b**, the locus folded: no insulated domain, no other transcription start within 1 kb. **c**, the promoter at ~400×: four guides in one promoter-like element spanning 30 bp — knockdown still ranges 2.8-fold.

---

## Author contributions (CRediT)

**Leonid Klarov.** Conceptualization, Methodology, Software, Formal analysis (statistics), Investigation, Visualization, Writing – original draft.

**Niranjani Adikessavane.** Formal analysis (chromatin and CTCF), Investigation, Validation, Visualization (figures), Writing – original draft, Writing – review & editing.

The two authors submit separate individual reports; each wrote their own. Both prepared the presentation together.

## Use of AI tools

We used Claude Opus 5.5 to help write analysis code and ChatGPT to search for relevant literature, including recent papers. AI tools also helped draft and edit the report, prepare figures and check calculations.

## Data availability

Primary screen (Zenodo 21282294), additional captures (Zenodo 20722064) and Jiang et al. (Zenodo 10520190).

## Code availability

https://github.com/niranjani04/crispri-perturbseq-chromatin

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
