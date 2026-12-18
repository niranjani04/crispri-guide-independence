# Reagent independence and chromatin context in a four-guide CRISPRi Perturb-seq panel

**How much of a CRISPRi Perturb-seq gene response belongs to the gene, and how much to the
guide RNA?**

Niranjani Adikessavane and Leonid Klarov · CBIO7102, Molecular Biology · MBZUAI, Abu Dhabi

[Final report](docs/Report.pdf) ·
[Mid-semester report](docs/midsem_report.pdf) ·
[Companion repository](https://github.com/eizorerad/one-gene-four-guides)

![Graphical abstract](docs/graphical_abstract.png)

This repository holds the chromatin half of a two-part project: guide mapping, chromatin and
transcription-factor annotation at every spacer, the within-gene feature tests, and the
enhancer architecture of each target locus. The statistical half — the pooling comparison,
the control-pool checks and the time-course captures — is maintained by L.K. in the
companion repository, and
[the section below](#the-other-half-of-the-project) says precisely which results live where.

K562 Perturb-seq, day 14, CRISPRi and CRISPRko. The question this repository follows from
end to end:

> When four guides target the same gene, do they behave as four independent measurements of
> that gene - and if they do not, does the chromatin context of the guide explain the
> difference?

The short answer is that they do not, and that it does not. Guide-to-guide disagreement
within a target is real and substantial, and no measured property of *where the guide sits*
accounts for it. The one chromatin signal that survives is a property of the **gene**, not
of the guide. The full argument, with a claim table grading each result as established,
supported, or suggestive, is in
[`reports/reagent_independence_report.md`](reports/reagent_independence_report.md).

**Datasets are not in this repository.** They total roughly 40 GB and are all public.
[`data/README.md`](data/README.md) lists every source with its accession, and
[`scripts/fetch_data.sh`](scripts/fetch_data.sh) downloads them into the layout the code
expects.

## Check it without downloading anything

Every headline number in the report is re-derived from the committed tables rather than
restated, so the central claims can be checked in seconds on a clean clone:

```
envs/chromatin-venv/bin/python scripts/check_reproducibility.py
```

It recomputes all 43 of them from `results/` and names any that moved, using the committed
tables alone — no network, no 40 GB download. It also runs automatically before every push,
from [`.githooks/pre-push`](.githooks/pre-push), which blocks a push whose numbers no longer
reproduce.

---

## The other half of the project

This project was done by two people and the code sits in two repositories, this one and
[`eizorerad/one-gene-four-guides`](https://github.com/eizorerad/one-gene-four-guides),
maintained by L. Klarov with a pinned Pixi environment and a single reproduction command.

**They overlap heavily, and that is deliberate rather than wasteful.** Knockdown
heterogeneity, the private-response tests, the near-match off-target search, CTCF context
and the agreement measurement itself were each built twice, independently, from separate
code. Where the two arrive at the same number it is a replication rather than a
restatement - and the places that matters most are the ones where the inputs differ too.
Both repositories test CTCF context from *different ENCODE K562 accessions*: compare
[`data/README.md`](data/README.md) here against `analysis/config/regulatory_k562_sources.json`
there. The enhancer result is measured here at the 60+60 budget as Spearman rho = 0.621 and
partial rho = 0.661, and recomputed against that repository's independently derived excess
disagreement gives 0.618 and 0.650, on a quantity neither pipeline was tuned for.

**Analyses only in this repository.** Transcription-factor occupancy at every spacer across
502 ENCODE K562 ChIP-seq experiments ([`scripts/chromatin/04_tf_occupancy.py`](scripts/chromatin/04_tf_occupancy.py)),
which is what establishes that a median of zero factors distinguish a gene's four guides;
the cis-silencing curve for targets whose guides sit near a second promoter
([`scripts/chromatin/05_cis_silencing_curve.py`](scripts/chromatin/05_cis_silencing_curve.py));
the ENCODE-rE2G enhancer architecture of each locus and its correlation with between-guide
disagreement; the full-transcriptome version of the agreement measurement
([`scripts/responses/19_agreement_full_space.py`](scripts/responses/19_agreement_full_space.py));
and the locus and promoter figures. Notebooks 10-13 and 01_11 are the documentation for all
of it.

**Analyses only in that repository.** The pooling comparison, in which three guides are
combined to predict a held-out fourth (`checks/paired_changes.csv`); the dependence of the
precision floor on which control cells are used (`checks/capture_controls.csv`); the day-7,
day-10 and A549 time-course captures, which this repository does not hold at all; the
simulation calibration of the agreement metric; and the Mixscale and external-dataset checks.

The enhancer analysis here has been offered upstream as a pull request, so the guide
mapping, TSS annotation, chromatin feature extraction and enhancer architecture will exist
in both places once it is merged.

---

## The enquiry, in order

Each stage lists the code that produces it and the results it writes. Notebooks render
directly on GitHub; every figure and table they reference is committed here.

### Stage 0 - What is in the object

Before any modelling: cell counts, guide assignment, control status, and the confounding
structure between modality and sample of origin.

| | |
|---|---|
| Code | [`scripts/02_preliminary_audit.R`](scripts/02_preliminary_audit.R), [`scripts/plot_dataset_overview.R`](scripts/plot_dataset_overview.R) |
| Results | [`results/preliminary_audit/`](results/preliminary_audit/) and [`results/simple_plots/`](results/simple_plots/) |

The conversion from the Seurat `.Rds` to the sparse cells-by-genes export every later stage
reads is [`scripts/01_convert_rds.R`](scripts/01_convert_rds.R), with the reader in
[`src/ogfg/io.py`](src/ogfg/io.py).

### Stage 1 - Does a guide measure its gene? (notebooks 01-06)

Builds up from one gene with four guides to a model of what disagreement between guides
would look like if it were only noise and differing knockdown strength.

| Notebook | Question | Run outputs |
|---|---|---|
| [01 Real data](notebooks/eng/01_real_data.ipynb) | Data structure, four COTL1 guides, programmes, resampling | [`runs/...notebook01/`](results/runs/20260909T062126Z_notebook01/) |
| [02 PDHA1 and RPL29](notebooks/eng/02_pdha1_rpl29.ipynb) | Target suppression and programme differences at 120 vs 240 cells | [`runs/...notebook02/`](results/runs/20260909T082040Z_notebook02/) |
| [03 PDHA1 cell states](notebooks/eng/03_pdha1_cell_states.ipynb) | Heme-score distributions, shift model, UMI composition | [`runs/...notebook03/`](results/runs/20260909T093141Z_notebook03/) |
| [04 Functional panels](notebooks/eng/04_pdha1_functional_panels.ipynb) | Heme synthesis, iron transport, measurability | [`runs/...notebook04/`](results/runs/20260909T105748Z_notebook04/) |
| [05 Common direction](notebooks/eng/05_common_direction.ipynb) | Can shared direction + strength + noise reproduce the disagreement? | [`runs/...notebook05/`](results/runs/20260909T115512Z_notebook05/) |
| [06 Fitting stability](notebooks/eng/06_fitting_stability.ipynb) | Sensitivity across 20 cell splits; within-guide precision | [`runs/...notebook06/`](results/runs/20260909T123453Z_notebook06/) |

### Stage 2 - The full panel, and transfer (notebooks 07-09)

| Notebook | Question |
|---|---|
| [07 Full panel](notebooks/eng/07_full_panel.ipynb) | All 16 targets at a 60 + 60 budget, two common-direction variants, zero-response control |
| [08 Guide transfer](notebooks/eng/08_guide_transfer.ipynb) | 60 cells spread over 1/2/3 source guides, evaluated on a held-out fourth |
| [09 Modality transfer](notebooks/eng/09_modality_transfer.ipynb) | CRISPRi vs CRISPRko across 12 common targets |

> **These three do not re-execute from data alone.** They read precomputed run directories
> produced by runner scripts (`scripts/13_run_guide_transfer.py` and siblings) that import
> `ogfg.common_direction` and `ogfg.guide_transfer`. Those two modules are **not in this
> repository** - see [Known gaps](#known-gaps). The notebooks and their saved outputs are
> committed and readable; the regeneration path is not complete.

### Stage 3 - The frozen response pipeline

The common substrate for stages 2 and 4: a deterministic export of per-cell, per-guide and
per-programme quantities, so that every downstream comparison runs on identical numbers.

| | |
|---|---|
| Code | [`scripts/responses/`](scripts/responses/) - `10_export_frozen.R` through `20_export_h5ad_frozen.py` |
| Method note | [`results/responses/responses_methods.md`](results/responses/responses_methods.md) |
| Results | [`results/responses/`](results/responses/) |

Sub-directories: `export/` (frozen per-group matrices), `metadata/` (barcode and assay
provenance), `altsets/` (the same analysis under GO-BP, Reactome, TFT and random gene sets -
the test of whether the Hallmark choice drives anything), `papalexi/` (the same pipeline on
an external eccite-seq dataset), `fullspace/` (gene-set-free control).

### Stage 4 - Chromatin context (notebooks 10-12)

| Notebook | Question |
|---|---|
| [10 Locus architecture](notebooks/10_locus_architecture.ipynb) | Where the guides actually sit, relative to TSS, CpG islands and regulatory elements |
| [11 Chromatin and reagent independence](notebooks/11_chromatin_and_reagent_independence.ipynb) | Does any chromatin feature predict knockdown depth or between-guide disagreement? |
| [12 How much belongs to the gene](notebooks/12_how_much_belongs_to_the_gene.ipynb) | Gene-level vs guide-level variance, and replication on an external dataset |

| | |
|---|---|
| Code | [`scripts/chromatin/`](scripts/chromatin/) - guide mapping, TSS annotation, feature extraction, enhancer architecture, TF occupancy, cis-silencing |
| Results | [`results/chromatin/`](results/chromatin/) |
| Extension note | [`reports/basis_tf_and_dataset_note.md`](reports/basis_tf_and_dataset_note.md) |

Guides are located by exact Aho-Corasick match of all 95 spacers (both strands) against the
GRCh38 primary assembly, then checked for NGG adjacency -
[`scripts/chromatin/map_guides.py`](scripts/chromatin/map_guides.py). Chromatin features come
from 19 ENCODE K562 files, listed in [`data/README.md`](data/README.md).

---

## Layout

```
config/           cohort definition and analysis settings
src/ogfg/         shared I/O and run-manifest helpers
scripts/          numbered pipeline stages (R + Python)
  chromatin/      guide mapping and chromatin feature extraction
  responses/      the frozen response export pipeline
notebooks/        10-12 (chromatin) and eng/01-09 (the core enquiry)
reports/          written reports with graded claim tables
results/          committed outputs - see note on size below
logs/             the download scripts used to fetch the reference data
data/             not committed; data/README.md lists every source
```

## Environment

Python 3.12.3, pinned in [`requirements.txt`](requirements.txt) (132 packages; the analysis
core is numpy 2.5.3, pandas 3.0.6, scipy 1.18.1, statsmodels 0.15.0, anndata 0.13.4,
pyranges 0.1.4, pyBigWig 0.3.26, pyahocorasick 2.3.1, pyfaidx 0.9.0.4).

```bash
python3 -m venv --without-pip envs/chromatin-venv
curl -sSL https://bootstrap.pypa.io/get-pip.py | envs/chromatin-venv/bin/python
envs/chromatin-venv/bin/pip install -r requirements.txt
```

The R scripts need R 4.3+ and `Matrix` only - they read the Seurat objects through stored
attributes rather than through Seurat, so neither Seurat nor SeuratObject is required.

## What is deliberately not here

**Five result files above 50 MB**, all regenerable from the scripts that wrote them:

| File | Size | Regenerate with |
|---|---|---|
| `results/responses/fullspace/expr_crispri.f32` | 5.28 GB | `scripts/responses/18_export_full_matrix.R` |
| `results/responses/altsets/TFT/programme_sums_own_crispri.csv.gz` | 112.8 MB | `scripts/responses/15_programme_sums_alt.R` |
| `results/responses/altsets/REACTOME/programme_sums_own_crispri.csv.gz` | 103.9 MB | `scripts/responses/15_programme_sums_alt.R` |
| `results/responses/altsets/GOBP/programme_sums_own_crispri.csv.gz` | 101.3 MB | `scripts/responses/15_programme_sums_alt.R` |
| `results/responses/altsets/RANDOM/programme_sums_own_crispri.csv.gz` | 96.1 MB | `scripts/responses/15_programme_sums_alt.R` |

The per-gene-set *summaries* those four feed (`programme_info_own_*.csv`, the agreement
tables) are committed, so the altsets conclusion is readable without them.

**Second renderings of material already here:** the HTML exports of the notebooks (GitHub
renders `.ipynb` natively) and `notebooks/eng/_translation/*.md`, which repeat the markdown
cells of those same notebooks as standalone prose.

**Course material and report drafts:** the slide decks, the speaker notes and the working
drafts of the final report. `docs/` holds the mid-semester report and two notebook
renderings that the notebooks link to; the figure files that the final report composes are
not here either, since they are only meaningful beside the text that cites them. The final
report will be added as a single PDF.

**Build artefacts:** `__pycache__/`, the 1.3 GB `envs/chromatin-venv/`, and a partial
download (`ENCFF336UPT.bigWig.part`).

## Known gaps

These are referenced by committed material but are not in the project tree, and were not
available when this repository was assembled:

- **`docs/protocol/*.md` and `docs/decisions/*.md`** - 10 files. The project convention is
  that analysis rules are frozen in a protocol or decision record *before* the calculation
  runs, and notebooks 05-09 link to them. Specifically:
  `docs/protocol/{guide-transfer-v1,modality-transfer-v1,panel-common-direction-v1}.md`,
  `docs/decisions/{006-common-direction-empirical-noise,007-fitting-split-stability,009-panel-axis-interpretation,010-equal-budget-guide-transfer,012-crispri-crisprko-transfer}.md`,
  `docs/reading/{03_jost2020_titrating_guides,15_pdha1_functional_panels}.md`.
- **`notebooks/assets/01_real_data_explainer_en.png`** and
  `notebooks/assets/02_pdha1_rpl29_explainer_en-v2.png` - linked from the notebook index.
- **`src/ogfg/common_direction.py` and `src/ogfg/guide_transfer.py`** - the analysis modules
  behind notebooks 07-09. `src/ogfg/io.py`, `manifest.py`, `config/cohort.yml` and
  `scripts/01_convert_rds.R` in this tree are **reconstructions**, not the originals; see
  [`src/README_RECONSTRUCTION.md`](src/README_RECONSTRUCTION.md).

Dropping those files into place requires no other change - the paths above are exactly where
the committed code and notebooks look for them.
