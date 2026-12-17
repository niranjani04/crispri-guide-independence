# CTCF section: presenter script and background

Companion to `docs/ctcf_slides.pptx` — the 5-minute CTCF part of the 10-minute class talk,
split between two presenters (Presenter 1: slides 1–3; Presenter 2: slides 4–5).

Sources for every number below: the CTCF summary of notebook 01.11
(`docs/nb01_11_ctcf_summary.pdf`, 30 October 2026) and the notebook itself
(`notebooks/01_11_ctcf_context.ipynb`). The mid-semester numbers come from
`docs/midsem_report.pdf` (24 October 2026).

**Headline:** CTCF does not explain why the four guides of one gene silence it differently,
but the data cannot rule it out either.

---

## 1. Background: the question and its link to the mid-semester work

The mid-semester report found two kinds of difference between guides of one gene. The CTCF
work tests one explanation for the first kind and checks one route for the second.

| Mid-semester finding | What the CTCF work asked |
| --- | --- |
| Guides silence their target to different depths in 9 of 16 genes; position and design score do not explain it (report Fig. 2) | Does CTCF under a guide weaken its knockdown? (A, B) |
| In 4 genes one guide has a response of its own; off-target silencing explains part of it (COTL1 g2), knock-on loss of ZFC3H1 another (STK24 g2) | Does any guide disrupt CTCF itself, the way STK24 g2 acts through ZFC3H1? (E) |
| Next step 2 in the report: extend the chromatin analysis to off-target sites | Are off-target promoters with CTCF silenced more often? (F, descriptive) |

**Why CTCF.** In CRISPRi, dCas9 fused to KRAB lands at the gene's start, guided by a 20-letter
guide RNA, and closes chromatin there. CTCF is a DNA-binding protein that, with cohesin, sets
boundaries between neighbouring stretches of the genome. If it sits where a guide lands, it
could hinder dCas9 or mark chromatin that resists KRAB, and the knockdown would be weaker.
The four guides of one gene land within 16–203 bp of each other, yet knockdown differs by up
to 3.2 log2 (COTL1).

---

## 2. Methods in plain words

CTCF cannot be measured in these cells, so the analysis borrowed public CTCF maps and laid
them over the 64 guide sites (16 genes × 4 guides, K562, day 14).

1. **The cells' response.** For each guide, each of 8,448 genes was compared between the
   guide's cells and control cells matched for sequencing depth (Wilcoxon rank-sum,
   Benjamini–Hochberg correction). Knockdown = log2 of the target's expression in the guide's
   cells over the controls; more negative = deeper.
2. **CTCF maps.** Five replicated CTCF ChIP-seq experiments from five labs (ENCODE: AKO, BPJ,
   EGM, DWE, DMA), plus cohesin (RAD21, SMC3) and Hi-C. A base counts as CTCF-bound only if
   peaks from at least 2 of the 5 experiments cover it. A guide's footprint is its 20-letter
   spacer plus PAM; the CTCF value under it is the median signal across experiments.
3. **Sharpness check.** Guides of one gene are 1–129 bp apart, so the analysis tested whether
   the five maps agree on which neighbouring guide has more CTCF.
4. **Main test (B1).** Within each gene, rank the four guides by CTCF under them and by
   knockdown depth (Spearman ρ over 4 points). Average ρ over the 9 genes whose guides truly
   differ in knockdown (set A). Compare against shuffles of guide labels within genes. Holm
   correction over the two B tests.
5. **Does a guide disrupt CTCF (E)?** Three RNA readouts: (a) lower CTCF mRNA; (b) CTCF target
   genes (CollecTRI regulon) shifted; (c) a response resembling the CTCF knockdown in the
   Replogle 2022 screen.
6. **Two questions planned but stopped.** C: does repression spread to neighbouring genes
   unless CTCF blocks it? D: do responding genes sit at CTCF-bound promoters? Each was stopped
   when no fair comparison could be built.

**Safeguards**

- Every statistic, threshold and reading rule was fixed before anything was computed
  (decision 300), and reviewed by two AI advisors. Amendments 2–6 came after results were seen
  and are flagged as such.
- Placebos: every E readout was also run on random groups of control cells of the same size.
  If a placebo "finds" an effect, the method is broken. None did.
- Cells are not replicates: per-cell p-values rank genes within this experiment; they do not
  stand in for a repeated culture.

---

## 3. Results by question

No question produced a finding: B1 missed its threshold, C and D could not be tested, and E
found no candidate among 64 guides.

### A. Where CTCF is

Within 100 kb of every gene there are 2 to 15 CTCF regions. But in the window around the
gene's start (−500 to +700 bp) no peak is called at all for 12 of 16 genes. Only at EPB41L2 do
guides sit inside a CTCF region: 4 of 64 guides. Cohesin (RAD21) rises 6- to 69-fold inside
every window, so it, not CTCF, is the consistent feature at these promoters.

*Caveat:* an empty row is not the same as no CTCF. At STK24, 4 of 5 labs see enrichment about
150 bp upstream, yet none called a peak.

### How sharp the maps are

Across all 64 footprints, pairs of labs agree at Spearman ρ = 0.21 to 0.61. Within a gene, the
mean agreement of a pair runs from −0.225 to +0.483 over the nine set-A genes. At SPAG7, two
labs show enrichment and three show depletion over the same four footprints. For 20 of 64
guides the CTCF value rests on fewer than five experiments. This limits how B1 may be read,
but not E or F, which do not use the feature.

### B1, the main test (CTCF under the guide vs knockdown depth, 9 genes)

Mean ρ = **+0.41** — more CTCF with weaker knockdown — in 7 of 9 genes; bootstrap interval
+0.06 to +0.71; nominal p = 0.033, **Holm-adjusted p = 0.065, so the criterion was not met**.

Three qualifications:

- **Position cannot be separated from CTCF.** Within a gene, CTCF nearly tracks the guide's
  offset from the start: the absolute correlation is at least 0.77 in 6 of 9 genes, and
  exactly 1 in three of them.
- **No single lab sees it.** Repeating B1 with each lab's own signal gives mean ρ from −0.15
  to +0.25, varying in sign; smallest adjusted q = 0.78.
- **Power is low.** At a true correlation of 0.3 / 0.5 / 0.7 the test would find it in
  21 / 65 / 97% of runs.

### B2 (promoter CTCF vs the gene's mean knockdown, 16 genes)

Partial ρ = +0.28, p = 0.31, interval −0.31 to +0.72. Neither an association nor its exclusion.

### C, spread to neighbours — not testable

Of 32 target–neighbour pairs, 27 have a CTCF region between the genes, and all 5 pairs without
CTCF are the nearest neighbours of their targets. The number of CTCF regions between two genes
is mostly set by distance (ρ = +0.76 over 117 neighbours). Repression simply fading with
distance would produce the same pattern as a CTCF barrier. This is a statement about the
design, not about CTCF, and gives no exclusion bound.

### D, responding genes at CTCF promoters — not testable

The plan was to match responding genes with similar non-responding genes on ten covariates.
The gates were fixed before any width was examined: at least 80% retention and worst imbalance
at most 0.10. Across widths of 0.25 to 2.0 SD, only 3 of 30 analysis units ever pass both, and
no width passes everywhere. D was not read. This shows the failure of *this* matcher, not that
no acceptable matching exists.

### E, does any guide disrupt CTCF — 0 of 64 on all three readouts

Placebos: 0 of 64 as well.

- **E(a), CTCF mRNA.** No decrease at q < 0.05; most negative z = −2.39 (CTBP1 g4). Sensitivity
  was measured, not assumed: CTCF is detected in only 15.6% of cells, so a simulated 50% loss
  is caught in 40 of 40 repeats, 30% in 16, 20% in 4, 10% in 0.
- **E(b), the CTCF regulon.** Smallest q = 0.987. Of 53 measured targets, 52 are activating, so
  the signed statistic carries little information about direction. Power was not quantified.
- **E(c), resemblance to a CTCF knockdown.** Smallest q = 0.21 (COTL1 g4). Reported as
  descriptive, not a calibrated test: with 300 reference profiles the smallest attainable p is
  1/301, so a rejection set of one to four guides is impossible in principle. The reference
  itself is weak — CTCF knocked down to only 0.65 of control in 109 cells.

### F, off-target promoters — descriptive, no test

Of 2,352 guide–gene pairs with a predicted promoter site, 36 are decreased. The share falls
steeply with mismatches: 25.0% at 0–2, 2.7% at 3, 0.7% at 4. CTCF-bound promoters carry the
higher point estimate in all three classes. No share was tested against another.

### G, replication

Nothing to replicate: no question called an association in K562.

---

## 4. Slide-by-slide script

Five slides, about 5 minutes. Timings leave a small margin.

### Slide 1 — Why do guides of one gene differ? Is it CTCF? · Presenter 1 · ~40 s

*Figure: schematic, panel B (CTCF at the guide).*

- From the mid-semester work: guides of one gene silence it to different depths, and position
  and design score don't explain it.
- CTCF is the next suspect: a boundary protein that, if it sits where a guide lands, could
  hinder dCas9 or resist KRAB, so the knockdown would be weaker.
- We used five independent CTCF ChIP-seq experiments; a site counts only if at least two agree.
- Every test and threshold was written down before computing anything.

### Slide 2 — CTCF is near the genes, not under the guides · Presenter 1 · ~50 s

*Figure: Fig. 2 (CTCF map around 16 genes).*

- Each row is a gene, centred on its start (dashed line). Coloured markers are where the four
  guides land. Blue bars are CTCF peaks, dark where at least two labs agree.
- **12 of 16 rows have no bar at all.** Only at EPB41L2 do guides sit inside a CTCF region.
- The right panel: CTCF *is* in every gene's wider neighbourhood (2–15 sites within 100 kb),
  just not at the start.
- If asked: no bar is not the same as no CTCF — weak signal can exist without a called peak
  (STK24).

### Slide 3 — More CTCF, weaker knockdown? Only a weak hint · Presenter 1 · ~60 s

*Figures: Fig. 4a (main test) and Fig. 4c (CTCF vs position).*

- Within each gene we rank the four guides by CTCF under them and by knockdown depth. Right of
  zero means more CTCF, weaker knockdown.
- The ranking uses the **continuous** CTCF signal (the median log2 fold change across labs),
  not the yes/no peak calls of slide 2. That feature was fixed in the plan before computing,
  because absence of a called peak does not establish absence of enrichment.
- 7 of the 9 genes whose guides truly differ lean that way; the average is +0.41. The grey band
  is where chance puts the average. We're just outside it — but after correcting for two tests
  **p = 0.065, so it missed the pre-set threshold**.
- Right panel: in 6 of 9 genes CTCF level and guide position are almost the same ranking, so
  even a real trend could just be position.

**Handover line:** "So CTCF at the guide doesn't explain it. But could a guide be disrupting
CTCF itself?"

### Slide 4 — Does any guide disrupt CTCF itself? No · Presenter 2 · ~70 s

*Figure: Fig. 6a–c (three RNA readouts).*

- If a guide damaged CTCF, RNA should show it. Three checks: lower CTCF mRNA, shifted CTCF
  target genes, and resemblance to a known CTCF knockdown (Replogle 2022).
- Every check was also run on random groups of control cells (grey). If those had "found"
  something, the method would be broken. None did.
- No guide (blue) stands out from the grey cloud: **0 of 64 on all three**.
- Caveat: sensitivity is limited. A 50% loss is always caught, a 30% loss only 16 times in 40.

### Slide 5 — CTCF doesn't explain it, but isn't ruled out · Presenter 2 · ~60 s

*No figure: three boxes.*

- **Not supported:** CTCF is rarely under the guides, the main test missed its threshold, and
  no guide disrupts CTCF.
- **Not ruled out:** public CTCF maps are too blurry to tell apart guides tens of base pairs
  apart.
- **What would settle it:** CTCF measured at guide resolution (CUT&RUN or CUT&Tag) in these
  cells.
- Tie back to the first half: off-targets explain part of why guides of one gene differ; CTCF
  does not explain the rest.

---

## 5. Likely questions

**"If CTCF tracks position, isn't this just a position effect?"**
It can't be told apart on these data. Position stays an unresolved alternative explanation,
not a quantified or ruled-out one. Note also that the mid-semester report found distance to
the start does *not* predict knockdown within a gene over 16 genes (ρ = −0.13), so the two
results don't conflict — they use different gene sets and different statistics.

**"Why not just run C and D anyway?"**
Without matched comparisons any difference would reflect distance (C) or gene type (D), not
CTCF. Reporting such a number would have been worse than reporting none.

**"Was the plan changed after you saw results?"**
Yes, in part: amendments 2–6 were written after results were seen, and each is flagged in the
notebook. Three analyses were re-specified after a failure: the motif form of B, question D,
and the position adjustment of B1.

**"What happened to the position adjustment?"**
It was withdrawn as an analysis defect: it ranked floating-point noise, a residual that is
mathematically zero passing a check at about 1e−16 in four of nine genes.

**"Why five CTCF datasets and not one?"**
To see whether the answer depends on the lab. It does: no single lab's signal reproduces the
B1 trend, which is one reason it isn't read as a finding.

**"Slide 2 says there's no CTCF near the guides — so what is slide 3 even testing?"**
Two different measurements. Slide 2 shows *called peaks*, a strict yes/no needing at least two
labs to agree. Slide 3 ranks guides on the *continuous* signal, which has a value everywhere.
In a gene with no peak, the four guides still have four different, faint CTCF readings, and B1
ranks those. This is a genuine weakness, and it is why the five labs disagree so much within a
gene (Fig. 3b). It is not a contradiction: slide 2 undermines the physical premise of a CTCF
effect, slide 3 shows the faint signal can't be attributed to CTCF rather than position. Both
point the same way. We didn't stop after slide 2 because absence of a called peak does not
establish absence of enrichment — at STK24, four of five labs see 13-fold enrichment where
none called a peak.

*Worth knowing:* EPB41L2, the one gene where all four guides genuinely sit inside a CTCF
region, has ρ near +1 — but it isn't in set A, so it's an open circle in Fig. 4a and not in the
test. With n = 1 it proves nothing either way.

**"Does cohesin matter instead?"**
An exploratory screen of six cohesin subunit transcripts found uncorrected decreases for RAD21
(1 guide), STAG2 (1) and NIPBL (2), none in the placebos. Direction was not pre-specified and
no correction spans the six, so a cohesin response is **not** established.

---

## 6. Claims to make, and claims to avoid

**Defensible**

- CTCF is around all 16 genes but under only 4 of 64 guides, all at EPB41L2.
- B1 is a marginal association that did not meet its criterion and is confounded with position.
- No guide shows any of three RNA signs of CTCF disruption; sensitivity for E(a) is stated.
- C and D are statements about specified designs, not biological answers.

**Avoid saying**

- *"CTCF has no effect."* There is no exclusion bound. Say "no evidence", not "no effect".
- *"We tested 0 of N guides across all questions."* Each question is read in its own terms; a
  combined count cannot be formed from them. An earlier phrasing that did so was withdrawn.
- *"CTCF-bound off-target promoters are silenced more."* F is descriptive; no share was tested
  against another.
- *"Local GC content predicts knockdown depth."* **Retracted** — a between-gene artefact of a
  random-intercept model. The committed `reports/reagent_independence_report.md` still states
  it; do not repeat it.

**Numbers not to mix up.** The off-target percentages differ between the two documents because
they were built from different site lists. Quote one source, not a blend:

| Mismatches | Mid-sem report (Table 1, Search B) | CTCF summary (question F) |
| --- | --- | --- |
| 0–2 | 36% (13 of 36) | 25.0% (14 of 56) |
| 3 | 3.5% (6 of 171) | 2.7% (8 of 298) |
| 4 | 1.0% (13 of 1,284) | 0.7% (14 of 1,998) |
