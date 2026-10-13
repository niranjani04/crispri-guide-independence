# Reagent independence in a four-guide CRISPRi Perturb-seq panel, with chromatin context

**CBIO7102 · K562 · CRISPRi and CRISPRko, day 14 · extension of notebooks 01–09**

Source data: Drepanos et al. 2026, bioRxiv 10.64898/2026.07.04.736492; processed objects from
Zenodo record 21282294. All quantities below were recomputed from `K562_Day14_CRISPRi.Rds` and
`K562_Day14_CRISPRko.Rds` under the project's frozen representation. Resampled cells, cell splits
and different guides are **not** biological replicates; no quantity below is a biological
confidence interval.

---

## 1. Why this analysis

Notebooks 05 and 06 established that a common-direction model with per-guide amplitudes and real
cellular variability does **not** reproduce PDHA1's excess between-guide disagreement (observed
E 0.168–0.288 across 20 splits against model means of 0.002–0.013), while RPL29 is compatible with
that model. The candidate explanations left open were a nonlinear dose response, a mixture of cell
states, and unspecified "reagent properties".

This report tests explanations that require information outside the expression matrix: where each
guide actually sits in the genome, what chromatin it sits in, and how independent the four guides
of a gene really are. The original framing of the extension — KRAB-mediated heterochromatin
spreading as the driver of guide-specific responses — was demoted to a supporting role on evidence
collected here and recorded in §6.

## 2. What was rebuilt, and whether it matches

The frozen representation was rebuilt from the stored objects without Seurat, by reading the S4
attributes directly. Every deterministic count reproduces exactly:

| Quantity | Notebooks | Rebuild |
|---|---|---|
| Cells in the object | 111,899 | 111,899 |
| 16-target panel plus controls | 91,135 | 91,135 |
| Intergenic control cells | 15,188 | 15,188 |
| Four-guide eligible targets | 16 named | identical list, derived from 4 distinct spacers |

Resampled quantities agree to within the expected tolerance. Notebooks 05–07 reserve 40 % of each
guide's cells for model fitting; the rebuild resamples from all cells, so agreement better than
about 0.03 is not expected: PDHA1 E 0.1975 vs 0.194, PDHA1 `same` 0.4425 vs 0.440, CTBP1 E 0.0885
vs 0.087, RPL29 E 0.0029 vs −0.001, CTBP1-g4 `same` 0.1663 vs 0.157, and 12 of 16 targets with
`same` > 0.75 in both. MPG is the largest discrepancy (E +0.027).

As an external check, per-guide transcriptome-wide log fold changes were joined **by 20-nt spacer
sequence** to the authors' own SCEPTRE day-14 results (Zenodo 21136747): Pearson r = 0.910 over
1,000,026 spacer-by-gene pairs, r = 0.992 on the 11,877 SCEPTRE-significant pairs, per-guide
r 0.871–0.968. The response pipeline is therefore not the source of any result below.

All 95 spacers map to **exactly one** exact, NGG-adjacent site in the Ensembl 113 GRCh38 primary
assembly. No guide is multi-mapped, unmapped, or dropped.

## 3. The four guides of a gene are not four independent reagents

Within a target, the four guides span a median of only **38 bp** (maximum 189 bp, COTL1). Across
the 114 within-target guide pairs, **57 have overlapping protospacers** and **11 are
single-nucleotide frame shifts** of each other — same strand, midpoints 1 bp apart, 19 of 20 spacer
bases shared. TMED4 has three mutually frame-shifted guides; PDHA1 consists of two frame-shifted
pairs (g1/g2 and g3/g4) sitting ~29 bp apart on opposite strands.

This matters for interpretation: "four guides per gene" overstates reagent independence, and the
contrast developed across notebooks 02–04 (PDHA1 g3 vs g4) is a comparison between two spacers at
the same genomic position sharing 19 of 20 bases.

**But structural similarity does not translate into better agreement.** At the matched 60 + 60
budget with 100 resamples, median 1 − cosine across the eligible targets is 0.996 for frame-shifted
pairs, 0.978 for partially overlapping pairs and 0.989 for non-overlapping pairs. Within targets
that contain both kinds of pair, frame-shifted pairs agree better in 5 of 7 targets, which is not
statistically supported (sign test p = 0.453; Wilcoxon p = 0.469 on `other`, p = 0.156 on the
excess over `same`), and PDHA1 runs the other way.

A first descriptive pass using all cells per guide suggested a much larger effect (median 0.404 for
frame-shifted vs 0.643 for distinct pairs). That was an artefact of unequal precision between
guides and **disappeared once the budget was matched**. It is recorded here because it is the kind
of comparison that looks like a result until the budget is equalised.

## 4. Knockdown depth varies substantially; GC content explains part of it, position and accessibility none

There is real variation to explain. Across the 16 four-guide targets the median within-target SD of
log2 target knockdown is 0.684 and the median within-target range is 1.485 log2 units — a **2.80-fold
spread in knockdown depth between the four guides of one gene**. A variance partition puts
ICC = 0.32, so **68 % of knockdown variance is within target, not between targets**.

Mixed models of per-guide knockdown with a random intercept per target gene (n = 85 guides,
25 targets, 22 with ≥3 guides; fitted by ML so likelihoods are comparable):

| Model | logLik | AIC |
|---|---|---|
| intercept only | −124.92 | 255.8 |
| + \|TSS offset\|, strand | −124.66 | 259.3 |
| + spacer GC | −124.65 | 261.3 |
| + window GC (±250 bp) | −120.77 | 253.5 |
| + window GC + CTCF | −118.68 | **251.4** |
| + window GC + DNase + ATAC | −119.30 | 254.6 |
| + all chromatin (8 terms) | −116.67 | 255.3 |

**Local GC content predicts knockdown depth**: −0.475 log2 per SD, p = 0.0006 in the best model
(p = 0.0038 when entered alone), meaning GC-rich context gives deeper knockdown. CTCF signal adds a
weaker independent term (−0.295 per SD, p = 0.043); it is negatively correlated with GC
(ρ = −0.449), so the two are partly collinear and GC carries most of the signal. Against the
position-only model this is a likelihood-ratio improvement of 11.97 on 2 df, p = 0.0025.

Four things are **not** predictive. TSS offset and strand explain nothing in any model (p ≥ 0.24
throughout). Accessibility explains nothing — DNase p = 0.30, ATAC p = 1.00 — and adding the two
weakens GC rather than adding to it. Active-mark signal (H3K4me3, H3K27ac) explains nothing. And
critically, **GC content of the 20-nt spacer itself is not predictive** (p = 0.889 alone, p = 0.502
alongside window GC), so this is a property of the promoter's sequence context, not of the spacer.
GG count in the 12-bp PAM-proximal seed does not predict knockdown either (ρ = 0.080, p = 0.465) —
as expected, since seed composition is reported to predict promiscuity rather than efficacy.

The absence of a position and accessibility effect is design, not biology: CRISPick already confines
the library to the optimal window. TSS offsets have an interquartile range of just 6–46 bp against a
published optimum of 25–75 bp; 71 of 85 guides sit in a promoter-like (PLS) cCRE, 82 of 85 in a CpG
island, 77 of 95 in an H3K4me3 peak, and **none** in an H3K9me3 peak. The determinants established
by Horlbeck et al. and Radzisheuskaya et al. were measured across the full ±300 bp window on
libraries that included badly placed guides; they have no remaining purchase once the library is
restricted to the optimum. **Guide-to-guide variation in knockdown depth here is a sequence-context
effect, not a positional or chromatin-state one.**

Caveat on multiplicity: eight models and eight predictors were examined. The GC term would survive
a Bonferroni correction over the eight predictors (0.0038 × 8 = 0.030); the CTCF term would not.
Only 3 of 85 guides overlap a CTCF peak, so "CTCF signal" here is mostly low-level background and
the separate CTCF term should not be over-read.

## 5. The two focal cases, after elimination

### PDHA1: not dose, not position, not chromatin

Ordered by knockdown depth, with the HALLMARK_HEME_METABOLISM response that notebooks 02–04
developed:

| Guide | Spacer | Knockdown (log2) | Heme response (control SD) |
|---|---|---|---|
| g1 | ACAACCCAGGAGGCACGACG | −3.644 | 0.007 |
| g2 | CAACCCAGGAGGCACGACGC | −3.485 | 0.058 |
| g3 | GGCACCTGAAGGAGACTTGG | −2.687 | **0.441** |
| g4 | GGGCACCTGAAGGAGACTTG | −2.144 | −0.074 |

If dose drove the heme response, the two guides with the deepest knockdown (g1, g2) should show the
strongest heme signal. They show essentially none. The relationship is not monotone
(Spearman ρ = −0.20, p = 0.80, n = 4); g3 is an outlier, not a point on a dose curve. The pooled
g3 − g4 contrast is +0.515 control SD on 816 versus 1202 cells.

g3 and g4 are the frame-shifted pair: 1 bp apart, same strand, 19 of 20 bases shared, both in the
same PLS cCRE with DNase within 0.3 % and ATAC within 0.01 % of each other. PDHA1 also has **no
other gene's TSS within 1 kb of any of its four guides**, so cis effects have nothing to act on.

### CTBP1-g4: a reproducible reagent effect with no available explanation

| Guide | Knockdown (log2) | `same` (60+60) | Response norm (60+60) | GG in 12-bp seed |
|---|---|---|---|---|
| g1 | −2.715 | 0.370 | 1.386 | 3 |
| g2 | −3.072 | 0.376 | 1.433 | 2 |
| g3 | −2.935 | 0.452 | 1.389 | 1 |
| g4 | −2.937 | **0.166** | **2.334** | 2 |

At matched budget g4's response is 1.66× the mean of its siblings, with by far the best within-guide
repeatability, while its knockdown is indistinguishable from g3's. All four guides are sense-strand,
all in the same PLS cCRE, with DNase 1.685–1.700 and ATAC 109.05–109.10 — differences under 4 %.
g4's TSS offset (22 bp) is intermediate between g3 (6 bp) and g1 (34 bp). Its seed GG count is
unremarkable (g1 has more). All four are within 1 kb of the same single neighbour, the divergent
lncRNA CTBP1-DT, at offsets +70, +74, −94 and +82 bp — they share the neighbour but are not
equidistant from it, and g3 sits on the opposite side.

So for CTBP1-g4 the following are eliminated: knockdown depth, TSS offset, strand, accessibility,
promoter chromatin state, cCRE class, seed GG composition, and differential cis exposure. What
remains is a trans off-target effect not predicted by seed composition, or population structure not
recorded in the object — which brings us to the limitation that matters most.

### The cheapest remaining explanation is untestable in this object

Population structure — guide representation differing across the four staggered transductions — is
the cheapest alternative to a reagent-intrinsic effect. It **cannot be tested here**. The day-14
CRISPRi object carries only six cell-level columns: `orig.ident` (a single level,
`K562_Day14_CRISPRi`), three QC metrics, `Guide`, and a `modality` column that is confounded with
guide identity by construction. There is no capture, replicate, lane or transduction label, and no
barcode suffix. Every candidate stratification yields one non-empty stratum equal to the pooled
estimate.

This is **uncomputable, not null**, and the distinction matters: nothing here argues against a
population-structure explanation. Testing it requires the day-7 or day-10 captures, which carry two
technical replicates each.

## 6. Chromatin as a supporting result, not the lead

Three findings moved chromatin from the lead to a supporting role, and all three are worth keeping.

**Cis exposure is a property of the target, not the guide.** 48 of 85 targeting guides sit within
1 kb of the TSS of a gene other than their label, and 9 of the 16 eligible targets are exposed. But
exposure is **all-or-none in 25 of 25 targets** — never one or two guides out of four — and the
neighbouring gene set is **identical across a target's guides in 25 of 25 cases**. Differential
spreading therefore cannot produce guide-specific responses. Exposed neighbours include three
protein-coding genes: MGAT4B→SQSTM1, GNG5→SPATA1 and IFT25→LRRC42.

Because the exposure is shared by all four guides, it cancels in any guide-concordance metric — and
it demonstrably does: E is 0.063 for exposed targets versus 0.071 for unexposed
(Mann-Whitney p = 0.681). This is the caveat worth carrying: **a gene-level response label can be
partly the neighbour's response while every guide-concordance diagnostic looks perfect.** The
project's two worked examples, PDHA1 and RPL29, are both unexposed.

9 of 16 far exceeds the ~12.9 % genome-wide rate of protein-coding genes sharing a bidirectional
promoter within 1 kb, because this library selected genes in the top decile of expression with large
transcriptomic effects, which enriches for CpG-island bidirectional promoters.

**The sub-1 kb analysis is already published.** Drepanos et al. showed that numerous CRISPRi guides
reduce transcripts within 1 kb of their target site while no CRISPRko guide reduces a neighbour's
expression. Extending it was the original plan; confirming and contextualising it is what this
report does instead.

**The window where extension would be novel is where the mechanism is weakest.** dCas9-KRAB-specific
measurements put spreading at 853 bp (Thakore et al. 2015) and ~3 kb (Tarjan et al. 2019). The
tens-of-kilobases figures come from tethered-KRAB synthetic reporters, not dCas9 at an endogenous
promoter. Separately, a naive same-contact-domain rule achieves only 7 % precision at 72 % recall on
K562 CRISPRi data, so domain membership is a coarse exclusion criterion, not evidence of linkage.

**No guide sits in an enhancer belonging to a different gene.** 77 of 85 targeting guides fall
inside an ENCODE-rE2G-linked element, and **none** of those elements is linked to a gene other than
the guide's own label. The scenario where a guide silences a distal enhancer driving an unrelated
gene does not occur anywhere in this library.

## 6b. One exploratory positive: enhancer count tracks between-guide disagreement

Across the 16 four-guide targets, the number of ENCODE-rE2G-Extended enhancers linked to a target's
promoter correlates positively with **E**, the excess between-guide disagreement over that guide's
own remeasurement: Spearman ρ = 0.596, p = 0.015. It strengthens after controlling for within-guide
repeatability and response magnitude (partial ρ = 0.676, p = 0.004), and the same holds for summed
link score and for the DNase-only rE2G model (ρ = 0.56–0.57).

The association is specific to the excess. Enhancer count is essentially uncorrelated with
within-guide repeatability (ρ = 0.048, p = 0.859) and with response magnitude (ρ = 0.030,
p = 0.911), so it is not a precision or effect-size artefact. It is robust to leave-one-out:
p remains below 0.05 in all 16 subsamples (range 0.0072–0.0304), including after dropping SH3KBP1,
the 73-enhancer outlier.

Enhancer counts among the eligible targets are 0, 0, 0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 8, 9, 17, 73.
The six zero-enhancer targets have E between 0.022 and 0.088; the highest E values (MPG 0.273,
PDHA1 0.198, STK24 0.171) occur at 3–8 enhancers. The relationship is **not monotone at the top** —
COTL1 has 17 linked enhancers and E of only 0.071 — so the correlation reflects a graded ordering,
not a clean dose relationship. A binary zero-versus-nonzero split is not significant (p = 0.147).

The literature survey found no prior work relating enhancer-network topology to reagent
reproducibility, so this is the novel result of the chromatin strand. Two readings are available and
this analysis cannot separate them. Either repression nucleated at slightly different promoter
positions disrupts enhancer–promoter communication to differing degrees, giving genuinely
guide-dependent downstream programmes; or enhancer-rich promoters simply belong to more
regulatorily complex genes whose perturbation responses are more heterogeneous for reasons
unconnected to the guides. The second is the duller explanation and is not excluded.

**Treat this as hypothesis-generating.** n = 16, 28 correlations were computed (of which roughly
two are independent, since counts and score sums are near-duplicates as are the two rE2G model
variants), and no multiple-testing correction is applied. It needs an independent panel with more
four-guide targets before it can carry weight.

## 7. Claim table

| # | Claim | Evidence | Strength |
|---|---|---|---|
| 1 | All 95 spacers map uniquely and NGG-adjacently in GRCh38 | Aho-Corasick over 190 patterns, Ensembl 113 primary assembly | Established |
| 2 | The rebuild reproduces the notebooks' frozen representation | 3 deterministic counts exact; resampled values within 0.03; SCEPTRE r = 0.910 | Established |
| 3 | A target's four guides span a median 38 bp; 11 pairs are 1 bp frame shifts; 57 of 114 overlap | Pairwise coordinate audit | Established |
| 4 | Frame-shifted pairs do **not** agree better at matched budget | Medians 0.996 / 0.978 / 0.989; within-target 5 of 7, sign p = 0.453 | Supported (null) |
| 5 | Knockdown varies 2.80-fold within a target; ICC 0.32 | 16 four-guide targets, variance partition | Established |
| 6a | Local GC content (±250 bp) predicts knockdown depth | −0.475 log2/SD, p = 0.0006; LR vs position-only 11.97 on 2 df, p = 0.0025; survives Bonferroni over 8 predictors | Supported |
| 6b | Position, strand, accessibility, active marks and spacer GC do **not** predict knockdown depth | TSS offset and strand p ≥ 0.24; DNase p = 0.30, ATAC p = 1.00; spacer GC p = 0.889 | Supported (null) |
| 7 | PDHA1's heme difference is not a dose effect | Heme is not monotone in knockdown; ρ = −0.20, p = 0.80, n = 4 | Suggestive (n = 4) |
| 8 | CTBP1-g4's distinct response is not explained by any measured feature | Identical chromatin and knockdown, intermediate position, unremarkable seed | Supported |
| 9 | Cis exposure is all-or-none per target and invisible to E | 25 of 25 all-or-none; E 0.063 vs 0.071, p = 0.681 | Established |
| 10 | Population structure cannot be tested in this object | Metadata inventory: no capture/replicate/lane variable | Established (as a limitation) |
| 11 | No guide lies in an enhancer linked to a gene other than its label | 77 guides in linked elements, 0 with a non-label linked gene | Established |
| 12 | Enhancer count correlates with excess between-guide disagreement | ρ = 0.596, p = 0.015; partial ρ = 0.676, p = 0.004; LOO-robust | Exploratory (n = 16, 28 tests, non-monotone) |

## 8. Limitations

One capture, no independent cultures, and no batch variable — so the most plausible non-reagent
explanation for both focal cases is untestable here. n = 16 four-guide targets, and the pair-class
comparison rests on 7 targets containing both pair kinds; treat claim 4 as underpowered rather than
refuted. Most targets are measurement-limited: 12 of 16 have `same` > 0.75, and most pairwise
disagreements sit near 1.0, meaning response direction is unresolvable at this budget regardless of
pair structure.

Two chromatin features are missing. **No GRCh38 K562 MNase track exists** on ENCODE (hg19 only), so
nucleosome occupancy is not assessed — and it is the determinant with the strongest published
support, predicting CRISPRi activity at p < 10⁻⁸⁵ independently of sequence. Since TSS offsets span
−40 to +194 bp and nucleosome activity is periodic at ~190 bp, phase plausibly varies across guides
and could carry signal the tested features do not. A hg19→GRCh38 liftOver would close this, and it
is now more clearly worth doing: since a *sequence-context* feature (GC) turned out to predict
knockdown while chromatin-state features did not, nucleosome occupancy — which is itself strongly
sequence-determined and is the one determinant with p < 10⁻⁸⁵ support in the literature — is the
obvious missing term. CTCF signal was added only in a re-run after the first extraction (the
download stalled twice on a server that refuses byte-range resume).

Claim 7 rests on four points. Claims 4, 6b and 9 are null results, not demonstrations of
equivalence. Claim 12 is exploratory.

## 9. What would move this forward

Stratifying both focal contrasts by capture, using the day-7 and day-10 objects, which carry two
technical replicates each — this is the single highest-value next step, because it converts the one
untestable explanation into a testable one. Lifting the hg19 K562 MNase signal over to GRCh38 and
adding nucleosome phase to the knockdown model. And for CTBP1-g4 specifically, checking whether its
guide-specific differentially expressed genes are shared with guides against unrelated targets that
have similar seeds, which is the standard discriminator between trans off-target activity and a
target-linked effect.

---

### Files

On Lustre under `/l/users/n.adikessavane/projects/crispri_perturbseq/`:
`results/responses/` (per-guide LFCs, programme vectors, agreement tables, SCEPTRE join, methods),
`results/chromatin/` (guide coordinates, TSS annotation, chromatin features, enhancer architecture),
`scripts/responses/` and `scripts/chromatin/`. Reference data in `data/reference/`.
