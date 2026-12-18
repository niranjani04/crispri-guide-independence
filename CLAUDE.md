# CRISPRi Perturb-seq — project guide

Read this before writing code in this repository.

## What the project is

Reproducibility of CRISPRi-induced transcriptional responses across guides targeting the same gene,
in K562. The motivation is that deep-learning gene-perturbation models do not beat simple additive
linear baselines (Ahlmann-Eltze et al.), so the bottleneck may be the *training data*. The
deliverable is a **recommendation about how to build training data** — spend a fixed cell budget on
more guides or on more cells per guide — not a biological conclusion about any one gene.

Roadmap budget grid: 12/30/60/120/150 cells, one guide versus equally from three, evaluated against
60 cells of a held-out fourth guide. The baseline to beat is within-guide sampling noise: two
60-cell draws from the *same* guide.

Data: Drepanos et al. 2026, bioRxiv 10.64898/2026.07.04.736492, K562 day 14, ZIM3-KRAB-dCas9,
25 target genes x 4 guides + 10 intergenic control guides, low MOI, PIPseq.

## Layout

    data/reference/          Ensembl 113 GRCh38 FASTA+GTF, ENCODE K562 tracks (7.8 GB), MSigDB, CpG islands
    data/raw/                the .Rds Perturb-seq objects
    envs/chromatin-venv/     Python 3.12.3 venv: pandas, numpy, scipy, statsmodels, matplotlib,
                             pyranges, pyBigWig, pyfaidx, ipykernel, jupyter-server, nbconvert
    notebooks/               documentation notebooks (see conventions below)
    scripts/chromatin/       guide mapping, TSS annotation, chromatin feature extraction, enhancer architecture
    scripts/responses/       frozen-representation export, per-guide LFCs, agreement resampling
    results/chromatin/       17 tables + logs
    results/responses/       19 tables + logs
    reports/                 reagent_independence_report.md

Jupyter kernel: `crispri-chromatin`, display name "CRISPRi chromatin (project venv)".

## How to run things

- **Never run heavy work on the login node** (`lo-01`). Use `sbatch`, or `salloc --partition=ws-ia`
  then `srun --jobid=<id> --overlap --pty bash`. Partition `ws-ia` is the default: 48 CPU, 230 GB,
  1 GPU, 1-day limit. No `--account` is needed.
- Execute a notebook headlessly:
  `envs/chromatin-venv/bin/python -m nbconvert --to notebook --execute --inplace <nb>.ipynb`
- Verify it afterwards by parsing the JSON and counting cells, `image/png` outputs and
  `output_type == 'error'` entries. Do not assume it worked.
- There is no conda/mamba on this cluster. R is 4.3.3 **without Seurat** — the .Rds objects are read
  by attribute with `map_names()`, see `scripts/responses/10_export_frozen.R`.
- ENCODE's S3 redirect refuses byte-range resume, so a truncated download must be re-fetched whole.

## Notebook conventions

Notebooks are the project's documentation. Follow the house style in `notebooks/` and in the user's
own 01-09 series:

1. A markdown heading and a paragraph of **reasoning for the analysis** — why this, why now, what it
   would mean either way — *before* the code.
2. The code cell.
3. The figure or table.
4. A markdown cell **interpreting the result**, including what it does *not* establish.

Use `fig, ax = plt.subplots()` and `fig.savefig(...)`, never the `plt.*` global interface.
State the provenance of each input table in the section that uses it.

## Data traps — these have each cost time

- **Join by the 20-nt spacer, never by the g1..g4 label.** Labels are assigned by alphabetical
  spacer order within each target, independently per modality, so CRISPRi g4 and CRISPRko g4 are
  different reagents and neither matches the paper's numbering.
- `guide_coordinates.csv` calls the spacer `guide_sequence`; the response tables call it `spacer`.
- The CRISPRi object's `modality` column contains the value `CRISPRko` for some guides. Filtering on
  `modality == 'CRISPRi'` silently drops cells, including one COTL1 guide.
- IFT25 appears in the expression matrix under its older symbol **HSPB11**.
- Chromosome names: the guide tables are Ensembl (`19`), the ENCODE files are UCSC (`chr19`).
- The day-14 object carries only six metadata columns and no barcode suffix, so **population
  structure cannot be tested from it** — that needs the day-7/day-10 captures. Anything about batch
  is uncomputable here, not null.

## Established results — do not recompute these

- The frozen rebuild reproduces the notebooks exactly: 111,899 cells, 91,135 panel+controls, 15,188
  intergenic controls, 11,803 genes, 50 programmes. Cross-checked against the authors' SCEPTRE
  results at Pearson r = 0.910 over 1,000,026 pairs (r = 0.992 on significant pairs).
- All 95 spacers map uniquely and NGG-adjacently to Ensembl 113 GRCh38.
- **Reagent non-independence:** within a target the four guides span a median 38 bp; 57 of 114
  within-target pairs overlap; 11 pairs are single-nucleotide frame shifts. Frame-shifted pairs do
  **not** agree better at matched budget (median 1-cosine 0.996 vs 0.989 distinct).
- **Knockdown heterogeneity:** median within-target range 1.485 log2 (2.80-fold), ICC 0.32 — 68 % of
  knockdown variance is within target.
- **No measured feature predicts knockdown within a gene.** Ten features, exact within-gene
  permutation over all 24 label permutations per gene; smallest p = 0.070 (CTCF), Holm 0.700. This
  independently reproduces the user's notebook 01.6. Underpowered below a within-gene rho of ~0.5,
  so it is "no evidence", not "no effect".
- **RETRACTED:** local GC content predicting knockdown (p = 0.0006). That came from a
  random-intercept mixed model, which blends within- and between-gene contrast; there is ~7x more GC
  variation between genes than within. For this project's question only **within-gene estimators**
  are valid. Do not fit a random-intercept model to ask why the guides of one gene differ.
- **rE2G gene aliases:** ENCODE-rE2G is built on an older GENCODE, so two target labels are not the
  symbol the links files use: **IFT25 -> HSPB11** and **MOSMO -> C16orf52**. `GENE_ALIASES` in
  `scripts/chromatin/03_enhancer_architecture.py` handles both; notebook 11 already applied the
  IFT25 one itself, so rho = 0.621 was never affected.
- **Cis exposure is target-level:** 9 of 16 targets have all four guides within 1 kb of another
  gene's TSS, all-or-none in 25 of 25 targets, so it cancels in the agreement metric (0.063 exposed
  vs 0.071 unexposed, p = 0.68). It is label noise invisible to any concordance check.
- 84 of 85 guides fall in an ENCODE-rE2G-linked element, and **none** is linked to a gene other than
  its own label. Enhancer mislabelling is ruled out. (Was 77 before the gene-alias fix above.)
- **Exploratory, n = 16:** rE2G-Extended enhancer count vs excess between-guide disagreement E,
  Spearman rho = 0.62, p = 0.010; partial rho = 0.66, p = 0.005 controlling agreement level and
  response size. Specific to the excess. Three mechanisms remain confounded — rule out the boring
  one (enhancer-dependent genes are intrinsically noisier cell-to-cell) first, from control-cell
  variance alone.

## Open items

- Pull the day-7/day-10 captures to test population structure. Highest-value next step: it converts
  the one untestable explanation into a testable one.
- Lift the hg19 K562 MNase track to GRCh38. Nucleosome occupancy is the determinant with the
  strongest published support and the one feature not tested here.

