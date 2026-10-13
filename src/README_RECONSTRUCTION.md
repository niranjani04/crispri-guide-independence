# Reconstructed files

`config/cohort.yml`, `src/ogfg/{io,manifest}.py` and `scripts/01_convert_rds.R` were **not**
recovered from the authors' working copy — that copy lives on a different machine. They were
reconstructed from the access patterns visible in notebooks 01-09:

- the `cells.csv` column set, from the columns the notebooks index and the invariants they assert
  (`total_counts == nCount_RNA`, `pct_mito == percent.mt`, `is_control` dtype bool, `cell` unique);
- the three `counts_csc_*` binaries, from the explicit `np.memmap` / `np.fromfile` dtypes in
  notebook 01;
- the matrix orientation (genes x cells), from `np.diff(X.indptr) == n_genes_detected`.

**These are not the originals.** They are expected to be behaviourally equivalent for notebooks
01-06, and the notebooks verify that themselves: notebook 01 asserts the invariants above and will
fail visibly if the reconstruction is wrong.

Known gaps:

- `data/raw/coverage/K562_Day14_CRISPRi.csv` (the authors' published per-guide coverage table) was
  not available and has **not** been fabricated. The cell in notebook 01 that checks observed
  coverage against it will fail on a missing file. Deriving that table from the same data would
  make the check circular and is deliberately not done.
- Notebooks 07, 08 and 09 read precomputed run directories produced by `scripts/13_run_guide_transfer.py`
  and the `ogfg.common_direction` / `ogfg.guide_transfer` modules, none of which were available.
  They are not runnable here.

If the original `config/`, `src/` and `scripts/` become available, replace these outright.
