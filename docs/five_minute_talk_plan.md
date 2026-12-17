# Five-minute talk: the whole project in six slides

A cut of the project's main findings for a 5-minute slot, drawn from two existing sources:

- `docs/GUIDES_prefinal.pptx` — the 13-slide deck (referred to below as **P4**, **P6**, etc.)
- `docs/nb01_11_ctcf_summary.pdf` — the CTCF summary of notebook 01.11, and
  `docs/ctcf_slides.pptx`, the 5-slide CTCF deck built from it

**The headline:** the four guides of one gene are not interchangeable, and nothing we
measured explains why.

**Note on CTCF:** in a whole-project talk at this length, the CTCF work earns one slide.
Its result is null, and a null needs one clear statement, not five.

---

## The six slides

About 50 seconds each.

| # | Slide | Source | The one thing it says |
| --- | --- | --- | --- |
| 1 | **The puzzle** | P4 (`32.5 bp`) | The four guides of a gene are neighbours on the genome. Screens pool them as replicates |
| 2 | **They differ in strength** | P8 (`9 of 16`) | In 9 of 16 genes the guides silence the target to different depths, beyond noise |
| 3 | **They differ in kind** | P12 (`4 of 16`) | In 4 genes one guide moves genes the others don't — up to 513. Controls: zero |
| 4 | **Part of it is off-target** | P6 (`5 of 23`) | Five of COTL1 g2's decreases carry a near-copy of its 20 letters in their promoter |
| 5 | **Nothing measured explains the rest** | CTCF summary **Fig. 2a**, plus the 0.065 | 12 of 16 genes have no CTCF at the gene start; where tested, ρ = +0.41 but p = 0.065 and it can't be separated from guide position. Same null for position, accessibility, histone marks and methylation |
| 6 | **And mostly we can't even tell** | P10 (`12 of 16`) + the recommendation | A guide barely repeats itself in 12 of 16 targets. So: report per-guide responses and flag the odd ones before pooling |

**Why this shape.** Slides 2–3 are the findings. Slides 4–5 are the attempted explanations —
one partial success, one honest failure. Slide 6 is the limit, and the recommendation that
follows from it. Every slide carries a number, which suits the deck's existing callout style.

---

## What to say on each slide

**1. The puzzle (45 s).** Perturb-seq pools several guides per gene into one "gene response",
and those profiles now train models of cells. Pooling assumes the guides are replicates. On the
genome they certainly look like it: the median span of a gene's four guides is 32.5 bp, and the
widest set, COTL1, is 203 bp. All sit inside the design window just after the gene's start.

**2. They differ in strength (50 s).** Each gene, four guides, log2 of target RNA against
control. In 9 of 16 genes the four guides differ by more than measurement noise. COTL1 is the
clearest: g1 barely represses at −0.43, the other three reach −2.70 to −3.65. The seven
non-bold genes are *unresolved*, not equal — where the target RNA is seen in few cells the
intervals are wide.

**3. They differ in kind (50 s).** Not just strength. Counting the other genes each guide
moves, at equal cell numbers: in 4 of 16 genes a single guide carries a response of its own —
COTL1 g2 (53 genes), IFT25 g2 (56), SH3KBP1 g3 (116), STK24 g2 (513), while its siblings move
five or fewer. The control-against-control column is zero everywhere, so the comparison itself
is not manufacturing them.

**4. Part of it is off-target (50 s).** Where does a private response come from? Searching other
genes' promoters for near-copies of the guide's 20 letters: five of the 23 genes COTL1 g2 turns
down carry such a match. TTLL12 matches in 18 of 20 letters. Say the caveat out loud —
binding was never measured, the analysis is exploratory, and this explains only part of g2's
response and none of the increases.

**5. Nothing measured explains the rest (55 s).** This is the CTCF slide, and it has to read as
a finding rather than a gap. Suggested phrasing:

> "Four chromatin features and five independent CTCF datasets. None of them predicts which
> guide works better."

The specifics: CTCF is within 100 kb of every gene, but 12 of 16 have no called peak at the
gene's start at all, and guides land inside a CTCF region only at EPB41L2. Tested directly
within genes, ρ = +0.41 — but p = 0.065 after correction, so it missed the threshold set in
advance, and the CTCF signal tracks guide position so closely in 6 of 9 genes that the two
cannot be told apart. Position, accessibility, histone marks and methylation all return the
same null.

**6. And mostly we can't even tell (50 s).** The honest limit. Compare how far two samples of
*one* guide land from each other with how far two *different* guides of a gene land. In 12 of
16 targets a guide barely repeats itself at realistic cell numbers, so there is nothing to
compare. Only four targets are measurable. Then the recommendation: gene-level profiles should
report per-guide responses with a self-consistency yardstick, and flag guides with private
responses before pooling.

---

## What gets cut, and why

| Cut | Reason |
| --- | --- |
| P5, COTL1 volcano panels | P6 shows the same volcano *with* the off-target rings. Redundant |
| P7, COTL1 locus map | Its CTCF row is the one-gene version of what slide 5 now shows for all 16 |
| P9, fake guides on the programme map | Methodological: it validates the programme measure, which this cut does not use |
| P11, PDHA1 heme metabolism | Post-hoc by the notes' own admission. Good detail, wrong talk |
| P3, programme map introduction | Only needed if programme-level results are shown |
| CTCF slides 1, 3, 4 | Fold into slide 5 as one sentence; keep the figures as backup |

---

## Backup pack

Keep these after the closing slide. Each answers a predictable question.

| Question it answers | Slide to have ready |
| --- | --- |
| "Show me the actual CTCF test" | CTCF summary Fig. 4a, and Fig. 4c for the position confound |
| "Could a guide be breaking CTCF itself?" | CTCF summary Fig. 6 — 0 of 64 guides on three RNA readouts |
| "Is any of the private response specific and real?" | P11, PDHA1 heme: +0.434 SD in g3, −0.086 in its one-nucleotide neighbour g4 |
| "How do you know the programme patterns aren't noise?" | P9, fake guides: 20 of 50 programmes for COTL1 g2 against ~2.5 expected |
| "Does this hold outside this experiment?" | The precision result survives other representations, depth adjustment and days 7 and 10 — but is lost in A549 |

---

## Two things to settle before presenting

1. **Pick one off-target search and call it canonical.** Three exist in the project, with
   different denominators at 0–2 mismatches: 43% (report Search A), 36% (report Search B),
   25% (CTCF summary question F). They used different site lists. Quote one; mention the others
   only as a consistency check.
2. **Check the external CTCF claim.** The notes on P7 say *"external data, 92 genes: no
   association, p = 0.319."* That appears nowhere in the CTCF summary, which states under
   question G that no external data were fetched. Find out where it came from before it is
   said out loud.

---

## Claims to avoid

- *"CTCF has no effect."* There is no exclusion bound. Say "no evidence", not "no effect".
- *"The 12 unresolved genes show the guides agree."* Unresolved is not equivalent.
- *"Local GC content predicts knockdown depth."* Retracted — a between-gene artefact. The
  committed `reports/reagent_independence_report.md` still states it; do not repeat it.
- *"87/13 holds for every gene."* It holds on average; 4 of 16 genes support a per-gene number.
