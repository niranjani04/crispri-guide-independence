# Three proposed extensions: gene-set basis, transcription-factor occupancy, and a second dataset

A note on whether each is worth doing, what was done, and what came out. Two of the three were run
to completion on the existing data; the third is a proposal, because it needs data this project does
not hold.

Everything below is at the frozen 60+60 budget, seed 20260930, on the 16 four-guide CRISPRi targets.
`E` is the excess between-guide disagreement of notebook 11 section 7: how much more two *different*
guides of a gene disagree than two 60-cell resamples of *one* guide.

| | question | verdict | status |
|---|---|---|---|
| 1 | other proteins (TFs), not just accessibility and histone marks | **worth doing — and it was decisive** | done |
| 2 | gene-set collections other than Hallmark | **worth doing as a robustness check** | done |
| 3 | a dataset whose guides are not confined to the design window | **the most valuable of the three** | proposal |

---

## 2. Gene-set basis: does the Hallmark choice drive the results?

*(Taken first because idea 1's gene-level result is interpreted against it.)*

### Is it a good idea?

Yes, as a robustness check, and it is cheap. Every response in this project is a vector of 50
Hallmark programme scores, so *every* number downstream — `same`, `other`, `E`, the programme
outliers of section 4.1, the section 7 correlation — is defined relative to that basis. Nothing so
far shows the conclusions are not an artefact of those particular 50 sets.

The check is worth more if it includes a **null basis**: random gene sets of matched size. Real and
random bases agreeing would say that `E` is not reading pathway biology at all.

### Method

`scripts/responses/15_programme_sums_alt.R` recomputes per-cell programme sums for an arbitrary
`.gmt`, reusing the frozen pipeline unchanged — the same normalisation (`1e4·x/lib` over all genes,
then `log1p`), the same gene filter (detected in ≥1 % of calibration controls), the same seeded
three-way control-pool split, and the same cell order. It asserts that the cell order and pool
assignment reproduce `results/responses/export/cells_crispri.csv.gz`, which they do. Only the gene
sets differ.

Sets were filtered to 15–500 measured genes and subsampled to 250 with a fixed seed:

| basis | source | sets passing filter | used |
|---|---|---|---|
| HALLMARK | `h.all.v2025.1.Hs` (existing export) | 50 | 50 |
| REACTOME | `c2.cp.reactome.v2025.1.Hs` | 897 of 1,787 | 250 |
| GOBP | `c5.go.bp.v2025.1.Hs` | 3,055 of 7,583 | 250 |
| TFT | `c3.tft.gtrd.v2025.1.Hs` (TF target sets) | 266 of 505 | 250 |
| RANDOM | genes drawn from the retained universe, sizes matched to REACTOME | — | 250 |

`scripts/responses/16_agreement_altsets.py` then computes `same`/`other`/`E` per target in each
basis, with the resampling logic of `11_frozen_responses.py`. Run on the Hallmark export it
reproduces `guide_agreement_60_60.csv` to **max |ΔE| = 2.9 × 10⁻⁷**, which validates the port.

Output: `results/responses/agreement_by_space.csv` (5 bases × 16 targets).

### Result

**The gene ranking barely moves between bases — including the random one.**

Rank correlation of per-gene `E` (Spearman, n = 16):

| | HALLMARK | REACTOME | GOBP | TFT | RANDOM |
|---|---|---|---|---|---|
| HALLMARK | 1.00 | 0.97 | 0.89 | 0.93 | **0.90** |
| REACTOME | | 1.00 | 0.88 | 0.95 | **0.90** |
| GOBP | | | 1.00 | 0.91 | **0.92** |
| TFT | | | | 1.00 | **0.88** |

Median `E`: HALLMARK 0.067, REACTOME 0.052, GOBP 0.053, TFT 0.061, **RANDOM 0.029**.

Two conclusions, pulling in opposite directions:

1. **Reassuring.** Which genes have disagreeing guides is a property of the data, not of Hallmark.
   MPG, PDHA1, STK24 and EPB41L2 are at the top in all five bases; RPL29, SPAG7 and TMED4 at the
   bottom in all five.
2. **Deflating, and the more important of the two.** Random gene sets recover the same ranking at
   ρ = 0.88–0.92. So `E` is not measuring pathway-specific biology — it is measuring *global
   transcriptome divergence* between guides, re-expressed through whichever basis is chosen.
   Real sets roughly double the magnitude (median 0.067 vs 0.029), so they do concentrate the signal,
   but they do not change the ordering. **`E` should not be described as a statement about programmes
   or pathways.** Sentences of the form "these guides drive different Hallmark programmes" are a
   coordinate choice, not a finding.

**Section 7's enhancer correlation is partly basis-dependent** (Spearman of enhancer count vs `E`):

| basis | rE2G-Extended | p | standard rE2G | p |
|---|---|---|---|---|
| HALLMARK | 0.621 | 0.010 | 0.557 | 0.025 |
| REACTOME | 0.601 | 0.014 | 0.603 | 0.013 |
| GOBP | 0.438 | 0.090 | 0.530 | 0.035 |
| TFT | 0.460 | 0.073 | 0.452 | 0.079 |
| **RANDOM** | **0.432** | **0.095** | **0.502** | **0.047** |

It is significant in Hallmark and Reactome, not in GO:BP or TFT. The random basis reaches
ρ ≈ 0.43–0.50, i.e. the same size as the weaker real bases — further evidence that the correlation
rides on global divergence rather than on pathway content. The section 7 result should be reported
as basis-sensitive at n = 16.

### The question this did *not* answer: is the readout itself in the wrong place?

The above asks whether the *ranking of genes* is basis-dependent. The motivating question was
different and more serious: **if the guides act mainly on biology Hallmark does not cover, then the
response vector is the wrong readout and every number in notebook 11 is computed on a projection
that discards the effect.** Ranking stability does not address that — a projection can be stable and
still be mostly empty.

`scripts/responses/17_where_is_the_signal.py` tests it two ways.

**(A) Signal-to-noise, with dimension matched.** `same` is the signal-to-noise measure: it is
1 − cos between two disjoint 60-cell halves of *one* guide, so low means the guide's own response
direction is reproducible and ~1 means it is noise. It cannot be compared across bases of different
size, because cosine distances drift toward 1 as dimension grows — which invalidates the raw
comparison in the previous subsection. Every collection was therefore subsampled to Hallmark's 50
sets, 5 independent draws each:

| basis | `same` (lower = more signal captured) | sd over draws | mean `E` | response norm |
|---|---|---|---|---|
| **HALLMARK** | **0.787** | — | **0.091** | **1.077** |
| REACTOME | 0.837 | 0.008 | 0.067 | 1.038 |
| TFT | 0.839 | 0.010 | 0.086 | 1.013 |
| GOBP | 0.854 | 0.016 | 0.072 | 1.009 |
| RANDOM | 0.899 | 0.004 | 0.051 | 0.979 |

**Hallmark resolves the response better than every alternative**, and the gap to RANDOM (0.787 vs
0.899) shows real gene sets carry real structure. The obvious confound — Hallmark's sets are larger,
and averaging more genes reduces noise — does not explain it: **TFT has the largest sets of all
(median 118 measured genes vs Hallmark's 88) and performs worse.**

**(B) Where the between-guide differences actually sit.** A one-way F across each gene's four guides
on cell-level programme scores, for all 1,050 programmes of all five collections pooled, ranked
within each gene.

| basis | share of the pool | share of each gene's top 20 | enrichment |
|---|---|---|---|
| HALLMARK | 0.048 | 0.100 | **2.10×** |
| REACTOME | 0.238 | 0.281 | 1.18× |
| TFT | 0.238 | 0.278 | 1.17× |
| GOBP | 0.238 | 0.234 | 0.98× |
| RANDOM | 0.238 | 0.106 | 0.45× |

Hallmark is **2.1× over-represented** among the programmes that most separate a gene's guides,
despite being 4.8 % of the pool; random sets are depleted 0.45×. For its size, Hallmark is the most
efficient basis tested.

**But the per-gene picture is the opposite, and this is the part that supports the original worry.**
The single strongest guide-discriminating programme is **non-Hallmark in 14 of 16 genes**:

| gene | top programme | basis | F |
|---|---|---|---|
| STK24 | EGFR_TARGET_GENES | TFT | 53.4 |
| CTBP1 | REACTOME_DISEASES_ASSOCIATED_WITH_O_GLYCOSYLATION_OF_PROTEINS | REACTOME | 52.7 |
| **PDHA1** | **HALLMARK_HEME_METABOLISM** | HALLMARK | 37.3 |
| MPG | ZBTB1_TARGET_GENES | TFT | 36.1 |
| SH3KBP1 | HALLMARK_KRAS_SIGNALING_UP | HALLMARK | 23.0 |
| IFT25 | REACTOME_EUKARYOTIC_TRANSLATION_ELONGATION | REACTOME | 20.4 |

Two readings, both true:

- **For the project's conclusions, Hallmark is adequate.** It captures more signal per programme than
  any alternative, and PDHA1's top axis is exactly the HALLMARK_HEME_METABOLISM split that notebook
  11 sections 4.1 and 5.2 already describe. The headline results are not an artefact of a blind
  readout.
- **For describing what any individual gene's guides disagree *about*, Hallmark is usually not where
  the largest difference lives.** STK24 and CTBP1 have top axes with higher F than PDHA1's heme
  split, and neither is expressible in Hallmark. Any per-gene narrative built only on Hallmark is
  therefore reporting the largest difference *visible in that basis*, not the largest difference.

Caveats on (B): F is computed on all of a guide's cells, so guides with more cells carry more power,
and the values are not comparable between genes; no multiple-testing correction is applied, because
only the within-gene ranking is used. TFT "target gene" sets are defined by TF binding, which tracks
expression generally, so a high rank there is weak evidence for specific biology.
`GOBP_WALKING_BEHAVIOR` topping ETHE1 is a useful reminder that these are statistical rankings over
~1,000 correlated sets, not interpretations.

### What this does not establish

The subsample of 250 sets per collection is one seeded draw; a different draw would move the numbers
somewhat. The random sets are mutually independent, whereas real gene sets overlap heavily, so
RANDOM is not a perfectly matched null — the comparison of magnitudes (0.029 vs 0.067) is rougher
than the comparison of rankings.

### The decisive test: no gene sets at all

`scripts/responses/18_export_full_matrix.R` writes per-cell log1p-normalised expression for all
11,803 retained genes as a 5.3 GB float32 matrix (same normalisation, gene filter, pools and cell
order as the frozen export, asserted); `19_agreement_full_space.py` then computes `same`/`other`/`E`
with **every gene as its own dimension**. A gene-set basis is a projection and can only show what its
sets span; the full gene space spans everything measured, so it is the ground truth for this question.

**Gene-set bases do track it:**

| basis | rank correlation of `E` with the full transcriptome | p |
|---|---|---|
| REACTOME | +0.712 | 0.002 |
| **HALLMARK** | **+0.697** | **0.003** |
| TFT | +0.629 | 0.009 |
| RANDOM | +0.497 | 0.050 |
| GOBP | +0.418 | 0.108 |

**But the full transcriptome is far noisier, which is why the projection is needed at all:**
median `same` is 0.985 against Hallmark's 0.879, and only **4 of 16** genes have any detectable
response (`same` < 0.95) against **12 of 16** in Hallmark. Averaging genes into sets is what makes
the response measurable at a 60-cell budget. The ρ = 0.70 is therefore attenuated by noise in the
full-space estimate itself and should be read as a lower bound on how well Hallmark tracks the truth.

**One headline result is basis-dependent and should be checked before it is built on.** Ranking by
`E`, Hallmark vs full transcriptome:

| gene | `E` Hallmark | `E` full | rank Hallmark → full |
|---|---|---|---|
| **MPG** | 0.273 | 0.014 | **1 → 7** |
| EPB41L2 | 0.149 | 0.007 | 4 → 10 |
| CTBP1 | 0.088 | 0.050 | 6 → 2 |
| IFT25 | 0.054 | 0.020 | 10 → 4 |
| STK24 | 0.171 | 0.121 | 3 → 1 |
| PDHA1 | 0.198 | 0.046 | 2 → 3 |

PDHA1, SH3KBP1 and COTL1 barely move, so the notebook's central PDHA1 case is robust. **MPG does
not**: the panel's highest-`E` gene in Hallmark is unremarkable once all genes are counted. Since MPG
is also the gene whose guides silence their neighbour RHBDF1 by very different amounts (−0.13 to
−1.41 log2), it should not carry any argument until that is resolved.

---

## 1. Transcription-factor occupancy

### Is it a good idea?

Yes — and the result is more decisive than expected, in a direction worth knowing. The intuition
behind the question is sound: a guide landing where a particular protein is bound could plausibly
behave differently from one that is not, and the project had only tested accessibility, four histone
marks and CTCF.

The resolution objection of section 3 applies in advance (ChIP-seq peaks are ~150–300 bp; a gene's
guides sit within 30–53 bp), but that argument deserved to be *tested* with real proteins rather
than asserted — and the test also yields a gene-level predictor as a by-product.

### Method

`scripts/chromatin/04_tf_occupancy.py`. The ENCODE portal lists **771 K562 TF ChIP-seq experiments**;
525 distinct factors have a released GRCh38 IDR-thresholded narrowPeak file. Each file is streamed
from ENCODE, intersected with the ~120 small regions of interest, and discarded, so the download
costs essentially no disk. Regions: each guide's protospacer midpoint ± 250 bp (matching the
`*_mean_250` convention of `02_extract_guide_features.py`) and each target TSS ± 1 kb.

**502 of 525 factors retrieved**; 23 failed with connection resets from the ENCODE S3 redirect and
were skipped rather than allowed to abort the run.

Outputs: `results/chromatin/guide_tf_occupancy.csv` (85 guides × 502 factors, binary) and
`results/chromatin/promoter_tf_occupancy.csv` (25 genes × 502).

### Result (a): at guide level, this closes the question rather than opening it

| | |
|---|---|
| TFs bound at a typical gene's guides | **58** of 502 |
| TFs whose binding **differs** between the four guides of a gene | **0** (median) |
| worst case | COTL1, 11 discordant of 79 bound |
| number of TFs bound per guide: within-gene range (median) | **0.5** |
| the same, between-gene range | **114.5** |
| ratio | **229×** |

**No factor varies within enough genes to test.** Of 502, *zero* differ between guides in at least
four genes, so the within-gene permutation test of section 4 cannot even be constructed. This is a
stronger version of section 3's structural argument: at 229× it exceeds every feature in that
section's table except H3K27ac (541×).

Honest caveat: with a ± 250 bp window, two guides 30 bp apart share 94 % of their window, so near-zero
discordance is partly built in. But narrowing the window does not rescue the test — ENCODE peaks are
wider than the spacing between the guides. **The guide-level route is closed for sequence-specific
proteins too, and for the same geometric reason.**

### Result (b): at gene level, a new and competitive predictor

Counting distinct factors at the promoter (TSS ± 1 kb) gives a predictor of `E` that is *negative*
and more stable across gene-set bases than enhancer count:

| | ρ | p |
|---|---|---|
| promoter TF count vs `E` | **−0.587** | 0.017 |
| partial, controlling `same` and response size | **−0.610** | 0.012 |
| in REACTOME / GOBP / TFT / RANDOM | −0.60 / −0.58 / −0.59 / −0.50 | 0.013 / 0.017 / 0.017 / 0.047 |

It survives the check the project flagged as most important:

| control | ρ | p |
|---|---|---|
| `same` + response size | −0.598 | 0.019 |
| + target detectability | **−0.654** | 0.008 |
| + promoter DNase | −0.473 | 0.075 |
| + detectability + DNase | −0.561 | 0.030 |

and **target detectability alone does not predict `E`** (ρ = −0.13, p = 0.65). That is a direct, if
underpowered, strike against the "boring explanation" in CLAUDE.md — enhancer-dependent genes being
intrinsically noisier — at least in the form "poorly measured genes look like disagreeing genes".

**The two gene-level predictors are the same axis seen from opposite ends.** Promoter TF count and
enhancer count are strongly anticorrelated (ρ = −0.59 Extended, −0.62 standard), and when TF count
is controlled, the enhancer correlation falls to ρ = +0.47, p = 0.065 — no longer significant. The
axis runs from *promoter-driven* genes (busy promoters, few distal enhancers, guides that agree:
RPL29, SPAG7, NDUFV2, TMED4) to *enhancer-driven* genes (sparse promoters, more distal input, guides
that disagree: STK24, EPB41L2).

**The TF framing handles the two genes the enhancer framing cannot.** MPG and PDHA1 are the highest-`E`
genes in the panel yet have only 3 rE2G-Extended enhancers each — the clearest counterexamples to
section 7, and the subject of notebook 11 section 5.3. On promoter TF count they are not exceptions
at all: 54 and 53 factors against a panel median of 77. In fact all five highest-`E` genes sit below
that median (54, 53, 22, 20, 14), so the negative trend has no comparable outlier.

Promoter TF count has two further practical advantages over enhancer count: it is a direct
measurement (ChIP-seq peaks) rather than a model prediction (rE2G), and it does not depend on the
Extended-vs-standard choice that moved SH3KBP1 from 73 enhancers to 7.

### What this does not establish

n = 16 (15 where detectability is a covariate — IFT25 drops because its detection row is under
HSPB11). Promoter TF count correlates strongly with promoter DNase (ρ = 0.80) and detectability
(ρ = 0.67), which is the known "HOT region" effect: busy promoters are open, highly expressed
promoters. Controlling for DNase takes the result to p = 0.075, so **TF count may be a proxy for
promoter strength rather than for TF biology as such** — the direction of the finding does not
distinguish "many factors bound" from "strong, constitutive promoter". This predictor was also tried
*after* seeing enhancer count work, on the same 16 genes, so it carries an undeclared multiple-comparison
burden. Treat it as a hypothesis of the same status as section 7's, not a confirmation of it.

---

## 3. A dataset whose guides are not confined to the design window

### Is it a good idea?

**Yes — this is the most valuable of the three, and the only one that can answer the question the
other two cannot.** Sections 3, 4 and now the TF analysis all return the same structural answer:
within a gene, the four guides share their chromatin, so no baseline assay can explain why they
differ. That is a property of *this library*, not of CRISPRi. CRISPick placed every guide in the
narrow accessible window downstream of the TSS, so position has almost no variance to contribute —
the one gene where it does vary, GNG5 (designed around a TSS 377 bp from the one K562 uses), has the
weakest knockdown in the panel, exactly as the position intuition predicts.

A dataset with real positional spread would convert the project's strongest negative from "no
feature predicts guide effect" into the far more useful "position predicts guide effect up to X bp,
and beyond that nothing does".

### Two candidates, for two different questions

1. **Gasperini et al. 2019 (Cell), K562 enhancer-screen Perturb-seq.** ~5,000 candidate enhancers,
   each tiled by multiple guides at genuinely different positions within and around the element,
   with a single-cell RNA readout. This is the right dataset for the *positional* question: guide
   position varies by hundreds of bp by design, and the element-level architecture is the explicit
   variable. It also tests the cis-exposure question directly, since enhancer-targeting guides sit
   far from any TSS.
2. **Replogle et al. 2022 (Cell), genome-scale K562 Perturb-seq.** Guides are CRISPick-like, so it
   does *not* fix the positional problem — but it carries thousands of genes with multiple guides
   each. That is the only realistic route to power for the **gene-level** questions, where this
   project is stuck at n = 16: the enhancer-count and promoter-TF-count correlations above would go
   from "hypothesis at n = 16" to a properly powered test, with the predictors computed by the same
   `04_tf_occupancy.py` and `03_enhancer_architecture.py` already written here.

### Method sketch

The agreement machinery is already basis- and dataset-agnostic: `16_agreement_altsets.py` needs only
`cells_`, `targets_`, `group_info_`, `target_expr_norm_` and a programme-sum matrix in the frozen
layout. Porting a new dataset is therefore an export problem, not an analysis problem — write a
`10_export_frozen`-equivalent for its file format, and every downstream number here follows. The
budget must be re-fixed for the new cell counts (the 60+60 choice is specific to this panel), and
the control-pool split re-derived from that dataset's own non-targeting guides.

### Recommended order

Replogle first if the goal is to firm up the gene-level predictors — it reuses the most existing
code and directly addresses the n = 16 limit that qualifies every positive result in notebook 11.
Gasperini first if the goal is the positional question, which is the one the current panel is
structurally unable to answer.

---

## What changes in notebook 11 if these are accepted

1. **Section 7 should be labelled basis-sensitive.** ρ = 0.62 holds in Hallmark and Reactome; it is
   not significant in GO:BP or TFT, and a random basis reaches ρ ≈ 0.43–0.50.
2. **`E` should stop being described in pathway language.** Random gene sets reproduce the ranking;
   `E` measures global transcriptome divergence.
3. **Section 3's argument can be stated more strongly**, now that 502 sequence-specific proteins
   show a 229× between/within ratio and zero testable within-gene variation.
4. **The "boring explanation" has a first, partial answer:** target detectability alone does not
   predict `E` (ρ = −0.13, p = 0.65).
5. **Promoter TF count belongs beside enhancer count** as a candidate gene-level predictor — more
   stable across bases, directly measured, and it absorbs the enhancer correlation when controlled.
