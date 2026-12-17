# Speaker notes — slides 1–4 of `GUIDES_prefinal_2.pdf`

Written for the two presenters. Companion to `panel_presentation_guideline.md` (the 3–5 min plan,
13 Oct) and `midsem_report.pdf` (24 Oct). Every number below is traced to a file in this repo or
to the mid-sem report; where a slide number does **not** reproduce, it is flagged rather than
repeated.

Budget: these four slides are the setup. Keep them to **~2 min 15 s** of the five. The findings
are on slides 5–10.

---

## Before you start — three things to fix or decide

**1. Slide 4 has no title.** The title placeholder is empty in the file. Either write one
("Guides of one gene are not replicates: they silence it to different depths") or accept that the
slide opens with a bare figure.

**2. COTL1's span on slide 3 says 203 bp. This repo says 189 bp.**
`results/chromatin/guide_coordinates.csv` gives COTL1's four protospacer midpoints spanning
**189 bp**; outer edge to outer edge it is **208 bp**. `reports/reagent_independence_report.md`
line 55 also says "maximum 189 bp, COTL1". The slide's **32.5 bp median reproduces exactly** on
the midpoint convention over the 16 four-guide targets, so the median is right and only COTL1 is
off — 203 bp is probably a cut-site rather than midpoint measurement. Pick one convention and make
the two numbers agree. A panel member who read the report will notice.

**3. The off-target percentage has three values in circulation.** The mid-sem abstract says
"~40% at ≤2 mismatches"; Table 1 of the same report gives **43% (13/30)** for search A and
**36% (13/36)** for search B; the CTCF summary says 25%. These are different searches with
different denominators, not a contradiction — but decide now which one you will say out loud, and
say the same one both presenters. Recommended: **43% (13/30)**, naming it as search A.

---

## Slide 1 — Title: *One gene, four guides* (~25 s)

### On the slide
Title, the question as a subtitle, both names, and a CRISPRi mechanism schematic: the guide's
20 letters and the PAM, the seed region, dCas9 at the gene start, KRAB → KAP1 → SETDB1, the
H3K9me3 mark closing chromatin, fewer transcripts made.

### Say
> Perturb-seq silences one gene per cell and reads the whole transcriptome. In CRISPRi, a dead
> Cas9 fused to a KRAB repressor is led to the gene's start by a 20-letter guide RNA, and closes
> the chromatin there — that is the knockdown.
>
> Because any one guide may be weak or bind in the wrong place, screens use several guides per
> gene and pool their cells into one "gene response". These pooled profiles now train virtual-cell
> models. Our question is whether that pooling is safe: how much of the response belongs to the
> gene, and how much to the individual guide RNA?

Do not walk through the schematic protein by protein. Point at it once and move on — it is there
so nobody has to ask what CRISPRi is.

### Why this framing
From `panel_presentation_guideline.md` §1: the premise is Ahlmann-Eltze et al. — deep perturbation
models are not beating simple additive linear baselines, so the bottleneck may be the training
data rather than the architecture. **The deliverable is a recommendation about how to build
training data, not a biological claim about any one gene.** Saying that early pre-empts "so what
is the biology?"

### If asked
- *"Why CRISPRi and not knockout?"* — CRISPRi acts at the promoter, so where the guide lands
  matters in a way it does not for a cutting nuclease. The project also ran CRISPRko on the same
  genes, same cells, same lab: the guide-specific share is 13% for CRISPRi and **1.5%** for
  knockout. The effect is CRISPRi-specific.
- *"What is the dataset?"* — Drepanos et al., K562 day 14, dCas9–ZIM3-KRAB, 111,899 cells;
  the four-guide panel is 16 genes × 4 guides, **75,947 cells**, plus 15,188 intergenic
  control-guide cells.

---

## Slide 2 — The three hypotheses (~40 s)

### On the slide
Three schematics. Top-left **H-A · strength**: all four guides push the cells along one direction,
differing only in amplitude. Top-right **H-C · unresolved**: the same picture with large dashed
uncertainty circles, so you cannot tell which case you are in. Bottom **Why it matters**: g3 flies
off on its own axis because another gene carries a partial match for it, and the dashed arrow
shows what pooling returns — one blended "gene response".

### Say
> Pooling assumes the four guides are replicates. There are three ways that can fail.
>
> **H-A**: all guides push the cell in the same direction, just with different strengths. Pooling
> is then fine — you lose amplitude, not identity.
>
> **H-B** — the bottom panel — at least one guide adds a response of its own, for instance through
> an off-target site in another gene's promoter. Then part of what the screen labels "the gene's
> response" actually belongs to the reagent. That is the dashed arrow: pool the cells and you get
> a direction that is no guide's and not the gene's either.
>
> **H-C**: there are too few cells, and noise hides which of the two you are looking at.
>
> The point of the project is that you cannot tell these apart by eye. So we measure guide
> disagreement against a yardstick: how far a guide disagrees **with itself**.

### Important: name H-B out loud
The slide labels the top two panels H-A and H-C but the bottom panel is captioned "Why it
matters", not "H-B" — even though its own text says "under H-B part of it is the reagent". If you
do not name H-B, the audience hears a reference to a hypothesis that was never introduced. The
script above fixes this verbally; better would be to relabel the bottom panel.

### The hypotheses, verbatim from the mid-sem report §1
> H-A, all guides push the cell in one direction with different strengths; H-B, at least one guide
> adds a response of its own (e.g. via an off-target), so part of the "gene response" belongs to
> the reagent; H-C, noise is too large to tell H-A from H-B.

### The yardstick — have this ready, it is the project's main methodological move
Each guide's response is a point in a 50-dimensional space of MSigDB Hallmark programme scores,
with control cells at the origin. Distance is `1 − cosine`, which measures **composition** and is
deliberately blind to overall strength.

- **`same`** — one guide against *itself*: two disjoint cell samples. The sampling-noise floor.
- **`other`** — that guide against its siblings.
- **`E = other − same`** — what survives once sampling noise is subtracted.

Raw `other` confounds a real reagent difference with how precisely each guide happened to be
measured. `E` is the quantity the question is actually about. A target counts as **decidable** if
`same ≤ 0.75`.

### Don't
Don't say "we test three hypotheses" as if they were three statistical tests. H-A has a fitted
null model (the common-direction model, 20 pre-specified splits); H-B is established per gene by
differential expression; H-C is a precision statement, not a test. Say "three ways pooling can
fail".

---

## Slide 3 — Where the 64 guides sit (~25 s)

### On the slide
One row per gene, 16 rows. Horizontal axis: offset in base pairs from the design transcription
start, dashed vertical line at the start itself. Each dot is one guide; colour is knockdown depth
(darker = deeper). Light grey band = the window the design programme allows, darker band = its
preferred zone. Green/olive tick = the strongest K562 start signal for that gene; six genes have a
weak signal and no tick. Headline number: **32.5 bp**.

### Say
> Here is where all 64 guides actually sit. One row per gene, the dashed line is the gene's start,
> and every dot is a guide, coloured by how deeply it silenced the gene.
>
> The thing to see is that the four guides of a gene are **neighbours**. The median distance from
> a gene's first guide to its last is 32.5 base pairs — they all land in the same narrow window
> just downstream of the start, because the design programme puts them there. The widest set is
> COTL1, the top row, which is why COTL1 comes back later as the worked example.
>
> So these are not four independent probes of the gene. They are four nearly-overlapping reagents,
> and that is what makes the disagreement we are about to show surprising.

### Where the numbers come from
`results/chromatin/guide_coordinates.csv`, the 16 four-guide targets, protospacer midpoint to
protospacer midpoint: **median 32.5 bp** (verified by recomputation). Across all 25 targets in the
object it is 33.0 bp. COTL1 is **189 bp** on this convention — see the flag at the top of this
file about the slide's 203.

Note that `reports/reagent_independence_report.md` says "median of only 38 bp". That number does
**not** reproduce from `guide_coordinates.csv`; 32.5 does. Use the slide's number.

### The supporting facts worth having ready
From `CLAUDE.md` and the reagent-independence report: of the **114** within-target guide pairs,
**57 overlap** in sequence and **11 are single-nucleotide frame shifts** of each other. Frame-shifted
pairs do **not** agree better at matched budget (median `1 − cosine` 0.996 vs 0.989 for distinct
pairs). PDHA1 is two frame-shifted pairs about 29 bp apart on opposite strands.

### If asked
- *"Which dot is g1 and which is g4?"* — You cannot tell from this figure, deliberately. The
  g1–g4 labels are assigned by alphabetical spacer order within each gene, so they carry no
  biological meaning and are not comparable across modalities.
- *"Why do six genes have no green tick?"* — The K562 start signal is too weak to call a dominant
  transcription start for those genes. The offsets are still measured from the start the design
  programme used.
- *"Does distance to the start explain knockdown depth?"* — No. Within a gene, ρ = −0.13 for TSS
  distance and −0.16 for design score, Holm p = 0.92, with power 0.98 to detect a planted ρ = 0.7.
  That is "no evidence", not "no effect".

---

## Slide 4 — The guides silence to different depths (~45 s)

### On the slide
16 genes across the x-axis, four coloured dots each (g1–g4 left to right). Vertical axis is
log2(target RNA / control), so lower is deeper knockdown. Thick bar = 95% interval from the
guide's own cells; thin bar = the bootstrap including control cells. **Bold gene names** = its
four guides differ by more than measurement noise (Cochran's Q). Grey percentages along the top =
the fraction of control cells in which the target's RNA is detected at all, 2% to 82%. Dotted line
at roughly −4.3 = 5% of the control level. Headline: **9 of 16 genes**.

### Say
> Now the first question, which is about strength. Sixteen genes, four guides each, and the
> vertical axis is how much target RNA is left relative to control cells — lower means deeper
> silencing.
>
> In **nine of the sixteen genes**, shown in bold, the four guides disagree by more than
> measurement noise. Look at COTL1 on the left: g1 removes about a quarter of the transcript,
> −0.43 log2, while the other three remove 84 to 92% of it. Same gene, same cells, guides a few
> dozen bases apart.

> **Don't say "g1 barely touches the gene".** −0.43 log2 is 74% of the control level — a 23–26%
> reduction, which is a real effect, and g1 is in fact the *best-measured* of COTL1's four guides
> (1,208 cells, 29% target detection, against 5–7% for the others). The claim you want is the
> *relative* one: g1 leaves three-quarters of the RNA, its siblings leave 8–16% — 1.3-fold versus
> 12-fold. That contrast is vivid enough without overstating g1, and unlike "barely touches" it
> survives someone doing the arithmetic.
>
> Per-guide figures from `results/responses/per_guide_programme_vectors.csv`: g1 −0.384 (77% of
> control), g2 −3.134 (11%), g3 −2.649 (16%), g4 −3.600 (8%). The slide's existing note says
> −0.43 for g1 and −2.70 to −3.65 for the rest; the small gap is a different control pool. Quote
> whichever matches the figure you are projecting.
>
> One caution on reading this. The genes that are **not** bold are not "guides that agree" — they
> are "not resolved". Those grey percentages at the top are how often we even see the target's RNA
> in a control cell, and it ranges from 2% to 82%. Where detection is poor, like SH3KBP1 at 2%,
> the intervals are simply too wide to say anything.

### The method, in case you are asked to explain it
**Cochran's Q** is a heterogeneity test borrowed from meta-analysis. Each guide gives one estimate
of the knockdown with its own standard error. Q asks whether all four estimates are consistent with
there being a **single true knockdown value** for that gene, given how precise each estimate is. A
large Q means the spread between guides is bigger than their error bars can explain — so the guides
are genuinely different, not just noisily measured. The nine bold genes are those where Q rejects
the single-value model.

This matters for how you phrase it: Q tests *heterogeneity*, so a non-significant result is an
absence of evidence and specifically **not** evidence that the guides are equal. That is exactly
why the slide says "not resolved" rather than "no difference" — say it the same way.

> **Caveat if pressed:** the Cochran's Q computation lives in the co-presenter's notebook, not in
> this repository (`grep -ri cochran` over `notebooks/`, `scripts/`, `results/` and `reports/`
> returns nothing here). The figure and the 9-of-16 count come from there and from the mid-sem
> report. Don't claim to have re-derived it.

### Numbers behind the slide
- **9 of 16** genes with heterogeneous guides — mid-sem report §3, and the frozen rebuild
  reproduces the count.
- **Median spread 1.49 log2** across all 16 genes — a 2.8-fold range in knockdown within a target.
- **ICC = 0.32**, so **68% of knockdown variance sits within a target rather than between
  targets** (`CLAUDE.md`). This is the strongest one-line version of the finding; use it if you
  have a spare breath.
- Of **13 guide pairs at the same genomic site**, 5 still differ by more than 2 SE, against 0.6
  expected.
- Detection in control cells: **2% (SH3KBP1) to 82% (GNG5)**. This is a per-gene precision
  covariate and has to be controlled before any gene-level claim.
- Dotted line = 5% of control level, the misassignment floor. Below it guides are not compared to
  each other.

### If asked
- *"Could this just be different numbers of cells per guide?"* — Partly, and it is controlled:
  the thick bars are the guide's own cells, and the bold/not-bold call uses those errors. But the
  honest caveat from the report is that **the guide with the largest own response has the fewest
  cells in 9 of 16 genes**. Volunteer this rather than let it be found.
- *"Does knockdown depth explain the response difference?"* — No. The pairs that differ most in
  knockdown are not the pairs that differ most in response. Depth and composition are separate
  axes.
- *"What predicts which guide is strong?"* — Nothing we measured. Ten features — TSS offset,
  strand, DNase, ATAC, H3K4me3, H3K27ac, CTCF, spacer GC, window GC, GG-in-seed — tested by exact
  within-gene permutation over all 24 label permutations per gene. Smallest p = 0.070 (CTCF),
  Holm-adjusted 0.700. Say **"no evidence, not no effect"**: underpowered below a within-gene
  ρ of about 0.5.

### Do not say
- **Do not repeat the GC claim.** An earlier version of the reagent-independence report has local
  GC content predicting knockdown at p = 0.0006. It is **retracted** — it came from a
  random-intercept mixed model that blends within- and between-gene contrast, and there is roughly
  7× more GC variation between genes than within. Only within-gene estimators answer this
  question. The committed report has not yet been corrected, so do not quote section 4 of it.
- Do not say the non-bold genes "show the guides agree".

---

## Handover to slide 5

Whoever takes slides 1–4 should end on a sentence that sets up the rest:

> So the guides differ in **how deeply** they silence. The harder question is whether they differ
> in **what else they do** — and that is where the rest of the talk goes.
