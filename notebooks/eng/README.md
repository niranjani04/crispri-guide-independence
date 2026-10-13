# Research notebooks 01-09

The core enquiry, in order. Start with
[01_real_data.ipynb](01_real_data.ipynb); GitHub renders each notebook with its
saved figures, so no Jupyter kernel is needed to read them.

These are the English copies of the nine course-project notebooks. Explanations,
questions, code comments, docstrings and displayed messages are translated;
calculations, numerical results, embedded figures, cell order and saved execution
counts are preserved. They were built from the saved results without rerunning the
scientific analyses.

| Step | Notebook | Focus |
|---|---|---|
| 01 | [Real data](01_real_data.ipynb) | K562 CRISPRi data structure, four COTL1 guides, cellular programmes, resampling, and an overview of 16 genes. |
| 02 | [PDHA1 and RPL29](02_pdha1_rpl29.ipynb) | Target suppression, programme differences, individual-gene contributions, and samples of 120 versus 240 cells. |
| 03 | [PDHA1 cell states](03_pdha1_cell_states.ipynb) | Heme-score distributions, a simple shift model, joint gene detection, and UMI composition. |
| 04 | [PDHA1 functional panels](04_pdha1_functional_panels.ipynb) | Heme-synthesis enzymes, iron transport, membrane genes, measurability, and sensitivity to individual genes. |
| 05 | [Common direction](05_common_direction.ipynb) | Whether a shared direction, different strengths, and cellular noise explain PDHA1/RPL29 disagreement. |
| 06 | [Fitting stability](06_fitting_stability.ipynb) | Model sensitivity across 20 cell splits, the common axis, E, and within-guide precision. |
| 07 | [Full panel](07_full_panel.ipynb) | All 16 targets at a 60 + 60 budget, two common-direction variants, and a zero-response control. |
| 08 | [Guide transfer](08_guide_transfer.ipynb) | The same 60 cells distributed across 1/2/3 source guides, with evaluation on a held-out fourth guide. |
| 09 | [Modality transfer](09_modality_transfer.ipynb) | CRISPRi versus CRISPRko across 12 common targets, shared coordinates, programme maps, and target-expression diagnostics. |

The chromatin stage that follows these is in the parent directory:
[10](../10_locus_architecture.ipynb), [11](../11_chromatin_and_reagent_independence.ipynb),
[12](../12_how_much_belongs_to_the_gene.ipynb).

## Running them

Notebooks 01-06 execute against `data/interim/`, which `scripts/01_convert_rds.R`
builds from the raw `.Rds` after `scripts/fetch_data.sh`. Environment setup is in
the [root README](../../README.md#environment).

```bash
envs/chromatin-venv/bin/jupyter lab notebooks/eng/01_real_data.ipynb
```

Notebooks **07-09 do not re-execute**: they read precomputed run directories built by
runner scripts that import `ogfg.common_direction` and `ogfg.guide_transfer`, which are
not part of this repository. Their saved outputs are committed and readable. See
[Known gaps](../../README.md#known-gaps).

Project-root discovery works from either the project root or this directory.
