# Panel presentation guideline (3-5 minutes)

Agent-authored planning document, written 2026-10-13 from the executed notebooks, the two
reports, and `Project Roadmap - Niranjani`. It is not one of the project's protocol or
decision records, and no analysis rule in it was frozen before a calculation.

Every number below is traceable to a committed file. Where a number is fragile, the
fragility is stated next to it rather than in a footnote.

---

## 0. The sentence the panel should remember

> About **87 % of a CRISPRi Perturb-seq response belongs to the gene and about 13 % to the
> individual guide**. Nothing we measured predicts which guide gives which response, and
> pooling guides at a fixed cell budget fixes the response's *strength* but not its
> *composition*.

If you say nothing else, say that. Everything in the talk is either setup for it or a
caveat on it.

---

## 1. Slide plan

Five slides, one backup pack. Timings assume 4 minutes of speech and leave a margin.

### Slide 1 - Motivation and question (40 s)

**Say:** Perturbation-effect models for virtual cells are not beating simple additive
linear baselines (Ahlmann-Eltze et al., the roadmap's opening premise). The roadmap's bet is
that the bottleneck is the *input data*, not the architecture. If a gene's label in a
training set is estimated from one guide, how much of that label is the gene and how much
is the reagent?

**Research question, as stated in the roadmap:**

> How reproducible are the strength and composition of transcriptional programme responses
> across CRISPRi guides targeting the same gene in K562 cells, and how do cell number and
> guide pooling affect this reproducibility relative to within-guide sampling variability?

**Deliverable framing:** a recommendation about how to build training data, not a
biological claim about any one gene. Say this explicitly - it pre-empts "so what is the
biology?"

### Slide 2 - The data, and the evidence it is what we think it is (50 s)

This is the slide the instructions weight most heavily ("confirmation that the data exists
in the manner that you imagine"). Lead with the verification, not the description.

**What it is.** K562 Perturb-seq, day 14, CRISPRi - Drepanos et al., Zenodo record
21282294, `K562_Day14_CRISPRi.Rds`, 515,042,231 bytes. 111,899 cells; 91,135 in the panel
plus controls; 15,188 intergenic control cells. 95 guide labels = 85 targeting + 10
intergenic controls. Response space is 50 MSigDB Hallmark programmes (2025.1.Hs).
11,803 genes retained in CRISPRi, 12,329 in CRISPRko, 11,699 common.

**Three independent confirmations - this is the part to dwell on:**

| Check | Result |
|---|---|
| Rebuilt the frozen representation from the raw object | Every deterministic count exact: 111,899 cells, 91,135 panel+controls, 15,188 controls, the same 16 four-guide targets, 12 of 16 with `same` > 0.75; resampled quantities within 0.03 |
| Against the authors' own SCEPTRE differential expression (Zenodo 21136747) | Pearson **r = 0.910** over **1,000,026** spacer-by-gene pairs (Spearman 0.877); **r = 0.992** on the 11,877 pairs SCEPTRE calls significant; per-guide r = 0.871-0.968 across all 85 targeting guides |
| All 95 spacers against GRCh38 (Ensembl 113, Aho-Corasick over 190 patterns) | Every spacer maps uniquely and NGG-adjacently |

**Two things the inspection found that change the analysis** - say these, they demonstrate
real inspection rather than a described dataset:

1. **"Four guides per gene" overstates reagent independence.** Within a target the four
   guides span a median of **38 bp** (max 189 bp, COTL1). Of 114 within-target pairs,
   **57 have overlapping protospacers** and **11 are single-nucleotide frame shifts**.
   PDHA1 - the focal case through notebooks 02-05 - is two frame-shifted pairs ~29 bp apart
   on opposite strands.
2. **Target detection in control cells spans 2 % (SH3KBP1) to 82 % (GNG5).** Part of what
   reads as between-guide disagreement is a poorly detected target. This is a per-gene
   precision covariate and it has to be controlled before any gene-level claim.

Only 16 targets carry four distinct spacers; others in the object carry three or one.

### Slide 3 - What exactly is measured (40 s)

Keep this tight; it is the machinery, not the finding.

A cell's response is a 50-dimensional vector of Hallmark programme scores - all-gene UMI
normalisation, log1p, mean over measurable programme members, **target gene removed from
every programme**, scaled by control-cell SD. Distance is `1 - cosine`, which measures
**composition** and is blind to overall strength. MSE is reported alongside it because it
is not.

The decomposition is the whole idea, and it is one line:

- **`same`** - a guide against *itself*, two disjoint 60-cell halves. The sampling-noise floor.
- **`other`** - a guide against its siblings.
- **`E = other - same`** - what survives once sampling noise is subtracted.

Raw `other` confounds reagent difference with how precisely each guide was measured. `E` is
the quantity the question is actually about. **This is the main methodological development
beyond the roadmap**, which specified cosine distance, RMSE and vector magnitude but no
noise-subtracted contrast.

### Slide 4 - Results (100 s - the bulk of the talk)

Three findings. Give each one number and one qualifier.

**(a) The split: 87 % gene, 13 % guide.** Range across genes is **0.7 % for RPL29**, whose
guides are effectively interchangeable, to **31 % for PDHA1**, where nearly a third of the
response depends on which guide was used. *Qualifier: only 4 of 16 genes have a response
strong enough for the per-gene figure to be trusted.*

**(b) It is specific to CRISPRi.** Knockout guides on the same genes, same cells, same lab,
differing only in perturbation chemistry: **1.5 %**. Replicated on an outside dataset
(Papalexi et al. 2021 ECCITE-seq, THP-1, via scPerturb) with the same method, budget, seed
and resampling. *This comparison was not in the roadmap and is the strongest single piece of
evidence in the project* - it converts "guides differ" into "something about CRISPRi
specifically".

**(c) Pooling guides helps strength, not composition.** Distribute a fixed 60-cell budget
over 1, 2 or 3 guides, evaluate against 60 cells of a held-out fourth. Δ = d_k - d_1, so
negative is improvement.

- **MSE** improves for **14 of 16** targets, in every one of 20 splits for six of them.
- **Cosine distance** crosses zero for 14 of 16. Only CTBP1 (**-0.023**) and PDHA1
  (**-0.035**) improve in all 20 splits.
- For PDHA1 at three sources, cosine distance is **0.598** against a same-guide floor of
  **0.440**: improved, but the reagent disagreement is not eliminated.
- MPG and STK24 show why both metrics are needed - MSE falls in all 20 splits while
  direction does not improve, and the query norm shrinks (MPG 1.006 → 0.904). Averaging can
  pull the vector closer while weakening its components. That is not recovery of a common
  biological profile.

**Do not compress this into "pooling works".** The notebook explicitly refuses to, and a
panel member who reads the figure will catch it.

**(d) Nothing predicts the 13 %** - the elimination, in one breath. Knockdown depth varies
**2.8-fold** within a target (median within-target range 1.485 log2, ICC 0.32, so 68 % of
knockdown variance sits *within* target). **No measured feature predicts knockdown within a
gene**: ten features tested by exact within-gene permutation over all 24 label permutations
per gene, smallest p = 0.070 (CTCF), Holm-adjusted 0.700. That covers TSS offset, strand,
DNase, ATAC, H3K4me3, H3K27ac, CTCF, spacer GC, window GC, CpG o/e and GG-in-seed. Say it as
**"no evidence", not "no effect"** - the test is underpowered below a within-gene rho of
about 0.5. And knockdown depth does not explain response: the pairs that differ most in
knockdown are not the pairs that differ most in response.

> **Do not repeat the GC claim.** An earlier version of
> `reports/reagent_independence_report.md` section 4 reports local GC content predicting
> knockdown at p = 0.0006. That result is **RETRACTED** (see `CLAUDE.md`): it came from a
> random-intercept mixed model, which blends within- and between-gene contrast, and there is
> roughly 7x more GC variation between genes than within. Only within-gene estimators answer
> this project's question. The committed report has not yet been corrected. The gene-set basis is not driving it either - GO-BP, Reactome, TFT and random
sets all agree, and so does a gene-set-free control over all 11,803 genes.

**The one positive, flagged as exploratory.** Enhancer count linked to a target's promoter
(ENCODE-rE2G Extended) correlates with E: Spearman **ρ = 0.596, p = 0.015**, strengthening
to partial **ρ = 0.676, p = 0.004** after controlling for within-guide repeatability and
response magnitude; p < 0.05 in all 16 leave-one-out subsamples. Specific to the excess -
uncorrelated with repeatability (ρ = 0.048) and magnitude (ρ = 0.030).

*Say the caveats in the same breath, before anyone asks:* n = 16, 28 correlations computed
(~2 independent), no multiple-testing correction, not monotone at the top (COTL1 has 17
linked enhancers and E of only 0.071), and a binary zero-versus-nonzero split is **not**
significant (p = 0.147). The duller reading - that enhancer-rich promoters simply belong to
more regulatorily complex genes - is **not excluded**.

**The structural point worth making:** the chromatin signal that exists is at the level of
the **gene**, not the guide. That is why the practical recommendation is to annotate
training data rather than to select guides by genomic context.

### Slide 5 - Next steps (30 s)

1. **Rule out the dull explanation for the enhancer result first** - enhancer-dependent
   genes may simply be intrinsically noisier cell-to-cell. Testable from control-cell
   expression variance alone, no chromatin data needed. Do this before claiming anything.
2. **Control the per-gene detection covariate** (2-82 %) before any gene-level moderator claim.
3. **An independent panel with more four-guide targets** - the enhancer result cannot carry
   weight at n = 16.
4. **The modelling step the project is building toward:** a location-scale model in which
   each guide's response is drawn with a within-gene variance that is itself a function of
   the gene's regulatory architecture. Per-gene reliability then becomes a **weight on the
   training label** - which is the roadmap's deliverable, made concrete.
5. **A time course.** Zenodo 20722064 carries day 4, 7 and 10 K562 captures as well as day
   14. Whether the 13 % grows or shrinks with time since transduction is answerable with
   data already public.

---

## 2. Figures to show

All committed in the repository. Do not build new ones.

| Slide | Figure | Path |
|---|---|---|
| 4a | Share of response attributable to the reagent | `results/chromatin/fig_reagent_share.png` |
| 4c | Pooling at fixed budget | notebook 08, cell 9 (embedded, 1100x700, two axes) |
| 4d | Knockdown determinants | `results/chromatin/fig_within_gene_features.png` |
| 4d | Enhancer count vs disagreement | `results/chromatin/fig_enhancers_vs_disagreement.png` |
| 2 | Guide geometry at a locus | `results/chromatin/fig_pdha1_schematic.png` or `fig_locus_contrast.png` |

Notebook 10 carries 35 embedded figures, notebook 11 eight, notebook 12 one - use them as
backup rather than main slides.

---

## 3. What changed since the roadmap

Bring this as a backup slide. A panel that has read the roadmap will ask, and the changes
are defensible on their merits.

| Roadmap commitment | What was actually done | Why |
|---|---|---|
| CRISPRi day 14 only | Added **CRISPRko** day 14 (same genes, cells, lab) and an external **ECCITE-seq** panel (Papalexi 2021, THP-1) | Tests whether "guides differ" is general or CRISPRi-specific. It is CRISPRi-specific: 13 % vs 1.5 % |
| Metrics: cosine distance, RMSE, vector magnitude | All kept; **`E = other - same` added as the primary statistic** | Raw `other` confounds reagent difference with per-guide measurement precision |
| Budget grid 12 / 30 / 60 / 120 / 150 cells | Realised as a **matched 60 + 60** design (120 cells per guide in two disjoint halves) and a fixed-60 pooling experiment over 1/2/3 guides | **The full grid was not swept.** Be straight about this if asked - the cell-number axis of the roadmap question is only partly answered |
| 50 Hallmark programmes | Plus GO-BP, Reactome, TFT, random sets, and a **gene-set-free control over all 11,803 genes** | The basis choice had to be shown not to drive the result |
| No chromatin component | **Entire chromatin strand added** - notebooks 10-12, `scripts/chromatin/`, 19 ENCODE K562 tracks, rE2G enhancer links, 502 TFs, CpG islands, Hi-C | The natural next question once disagreement was established: does guide position explain it? Answer: no |
| "Which components reproduce, which differ in strength, which are guide-specific" | Answered as the 87/13 decomposition | This is the roadmap question, answered |
| Deliverable: recommendation on building training data | Sharpened to: **annotate per-gene reliability; do not select guides by genomic context** | Follows from the chromatin null plus the gene-level enhancer signal |

**An honest subtraction:** notebooks 07-09 cannot be re-executed from data alone - they read
precomputed run directories built by scripts that import `ogfg.common_direction` and
`ogfg.guide_transfer`, which the project does not have. Their saved outputs are intact and
were independently cross-checked (maximum independent-check error 3.8e-15 over 32,000
repetitions per metric), but the regeneration path is incomplete. If asked about
reproducibility, say this rather than letting it be discovered.

---

## 4. Question preparation

Ordered by how likely they are.

**"Isn't 13 % small?"**
Three reasons it matters more than its size. Nothing predicts it, so the reliable guide
cannot be chosen in advance. It is not a dose effect - knockdown strength is a separate
axis. And it does not shrink with more cells, because it is not noise. For a training label
built from one guide, it is a floor on the error.

**"n = 16. How seriously should we take the enhancer result?"**
Not very, and that is stated in the report. 28 correlations, roughly two independent, no
correction, non-monotone, and the binary split fails. It is hypothesis-generating and needs
an independent panel. Volunteer this before it is extracted from you.

**"Why cosine distance rather than correlation or Euclidean distance?"**
Cosine isolates composition; MSE covers the full vector including strength. Both are
reported precisely because they disagree - that disagreement is finding (c).

**"Are your 20 splits and 100 resamples replicates?"**
No, and every conclusion in the project states so explicitly. Resampled cells, splits and
guides are not biological replicates. There is one culture, one timepoint, one lab.

**"Why is the same-guide floor so high for some targets?"**
Poorly measured direction - STK24 and MPG sit around 0.80 and 0.82. That is the detection
problem, and it is why only 4 of 16 genes support a per-gene figure.

**"Could the 13 % be doublets, or multiple guides per cell?"**
Not assessed. Say so. Do not improvise a MOI argument.

**"Why not use all the cells?"**
40 % of each guide's cells are held in reserve so the measurement stays exactly comparable
to the earlier notebooks. A deliberate cost for comparability.

**"Why day 14?"**
It is the capture with both modalities. Days 4, 7 and 10 exist on Zenodo 20722064 and are
proposed as next steps.

**"Could you just pick the best guide?"**
Not from anything measurable - that is finding (d). Picking by similarity to a known
reference would use the evaluation response to make the selection, which the pooling
experiment deliberately avoids (it averages over designs chosen uniformly at random).

---

## 5. Claims to make, and claims to avoid

**Defensible, graded `Established` or `Supported` in the report's claim table:**
all 95 spacers map uniquely; the rebuild reproduces the notebooks; guides span a median
38 bp with 57 of 114 pairs overlapping; frame-shifted pairs do *not* agree better at matched
budget; knockdown varies 2.8-fold with ICC 0.32; no measured feature predicts knockdown
within a gene (ten features, exact permutation, smallest p = 0.070, Holm 0.700); CTBP1-g4's distinct
response is unexplained by any measured feature.

**Avoid saying:**

- "Pooling guides improves reproducibility." Only MSE improves consistently; composition
  does not.
- "Chromatin explains guide-to-guide disagreement." It does not. One gene-level correlation
  is exploratory.
- "PDHA1's heme difference is a dose effect." Graded *Suggestive*, n = 4, ρ = -0.20, p = 0.80.
- "87/13 holds per gene." It holds on average; 4 of 16 genes support a per-gene number.
- "Local GC content predicts knockdown depth." **Retracted** - a between-gene artefact of a
  random-intercept model. The committed report still states it; do not repeat it.
- "We validated on an independent dataset." The Papalexi panel is an independent *dataset*,
  not an independent *panel of four-guide targets* - it does not test the enhancer result.
