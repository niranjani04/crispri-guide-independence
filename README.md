# Reagent independence and chromatin context in a four-guide CRISPRi Perturb-seq panel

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

---

## The other half of the project

This project was done by two people, and the code sits in two repositories. Neither is a
subset of the other, and a claim in the report may be checkable in one, the other, or both.

| | This repository | [`eizorerad/one-gene-four-guides`](https://github.com/eizorerad/one-gene-four-guides) |
|---|---|---|
| Maintained by | N. Adikessavane | L. Klarov |
| Build | `requirements.txt`, 132 pinned packages | pinned Pixi environment, one reproduction command |

**Only here.** The guide-to-genome mapping and TSS annotation; extraction of DNase, ATAC,
H3K4me3, H3K27ac and CTCF signal at every spacer; the within-gene permutation tests over
nine chromatin and sequence features; the ENCODE-rE2G enhancer architecture of each target
locus and its correlation with between-guide disagreement; the locus and promoter figures;
and notebooks 10-13, which are the documentation for all of it.

**Only there.** The agreement resampling at other cell budgets; the pooling comparison, in
which three guides are combined to predict a held-out fourth; the capture-to-capture and
control-pool robustness checks across the day-7, day-10 and A549 captures; and the
cross-chemistry comparison against CRISPRko and the ECCITE-seq panel.

**Where they overlap, they were run independently, which is the point.** Both repositories
test CTCF context, and they do it from *different ENCODE K562 accessions* - compare
[`data/README.md`](data/README.md) here against `analysis/config/regulatory_k562_sources.json`
there - so agreement between them is a replication rather than a restatement. The same holds
for the enhancer result: measured here at the 60+60 budget it gives Spearman rho = 0.621 and
partial rho = 0.661, and recomputed against that repository's independently derived excess
disagreement it gives 0.618 and 0.650. Neither pipeline was tuned for the other's numbers.

The enhancer analysis has been offered upstream as a pull request to that repository, so
that its own agreement estimates and this chromatin annotation can be run in one place.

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

**Second renderings of material already here:** the HTML exports of notebooks 01-09 (GitHub
renders `.ipynb` natively) and `notebooks/eng/_translation/*.md`, which repeat the markdown
cells of those same notebooks as standalone prose.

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
