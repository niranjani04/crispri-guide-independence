# Data

Nothing in this directory is committed. The full set is about 40 GB and every file is
public. From the repository root:

```bash
bash scripts/fetch_data.sh          # everything the committed code reads (~13 GB)
bash scripts/fetch_data.sh --help   # fetch individual groups
```

The byte sizes below are the exact ones the analysis ran against. `fetch_data.sh` checks
each download against them and refuses to leave a short file in place.

## Required by the committed code

### 1. Perturb-seq objects

Zenodo [10.5281/zenodo.21282294](https://doi.org/10.5281/zenodo.21282294) -
*Head-to-Head CRISPRko CRISPRi Perturb-seq: Aligned, filtered data with guide assignments*

| File | Bytes |
|---|---|
| `data/raw/K562_Day14_CRISPRi.Rds` | 515,042,231 |
| `data/raw/K562_Day14_CRISPRko.Rds` | 541,837,996 |

Read by `scripts/01_convert_rds.R`, `scripts/02_preliminary_audit.R`,
`scripts/plot_dataset_overview.R`, `scripts/chromatin/01_verify_attr_read.R`, and declared
in `config/cohort.yml`.

### 2. SCEPTRE differential-expression results

Zenodo [10.5281/zenodo.21136747](https://doi.org/10.5281/zenodo.21136747) -
*Head-to-Head CRISPRko CRISPRi Perturb-seq: Differential Expression Analysis results*

| File | Bytes |
|---|---|
| `data/external/sceptre/d14_K562_CRISPRi_SCEPTRE_results.csv` | 297,313,677 |
| `data/external/sceptre/d14_K562_CRISPRko_SCEPTRE_results.csv` | 308,538,769 |

Read by `scripts/responses/11_frozen_responses.py`. The record also holds day 4, 7 and 10
results for K562 and A549; this analysis uses day 14 only.

### 3. ENCODE K562 chromatin

19 files from [encodeproject.org](https://www.encodeproject.org/), downloaded to
`data/reference/encode/`. Accession, format, assay and output type:

| Accession | Format | Assay | Output type |
|---|---|---|---|
| ENCFF357GNC | bigWig | ATAC-seq | signal p-value |
| ENCFF821KDJ | bed.gz | DNase-seq | peaks |
| ENCFF413AHU | bigWig | DNase-seq | read-depth normalized signal |
| ENCFF970QAX | bed.gz | ENCODE-rE2G | element-gene links |
| ENCFF976OKL | bed.gz | ENCODE-rE2G | thresholded element-gene links |
| ENCFF269DKY | bed.gz | ENCODE-rE2G extended | thresholded element-gene links |
| ENCFF126GED | bedpe.gz | intact Hi-C | contact domains |
| ENCFF256ZMD | bedpe.gz | intact Hi-C | loops |
| ENCFF396BZQ | bed.gz | ChIP-seq CTCF | optimal IDR thresholded peaks |
| ENCFF336UPT | bigWig | ChIP-seq CTCF | signal p-value |
| ENCFF038DDS | bed.gz | ChIP-seq H3K27ac | replicated peaks |
| ENCFF465GBD | bigWig | ChIP-seq H3K27ac | signal p-value |
| ENCFF049HUP | bed.gz | ChIP-seq H3K27me3 | replicated peaks |
| ENCFF582IMB | bigWig | ChIP-seq H3K27me3 | signal p-value |
| ENCFF616DLO | bed.gz | ChIP-seq H3K4me3 | replicated peaks |
| ENCFF405ZDL | bigWig | ChIP-seq H3K4me3 | signal p-value |
| ENCFF963GZJ | bed.gz | ChIP-seq H3K9me3 | replicated peaks |
| ENCFF632NQA | bigWig | ChIP-seq H3K9me3 | signal p-value |
| ENCFF464BRU | bed.gz | cCRE registry | candidate cis-regulatory elements |

Read by `scripts/chromatin/02_extract_guide_features.py`, `03_enhancer_architecture.py`,
`04_tf_occupancy.py` and notebooks 10 and 11.

Note on the rE2G link files: the column names arrive in a `#chr`-prefixed header line, and
the standard (ENCFF970QAX, 19 columns) and extended (ENCFF269DKY, ~50 columns) variants
differ in width, so the score column must be found **by name**, not by index.
`03_enhancer_architecture.py` already does this.

### 4. Reference genome and annotation

Ensembl release 113, `ftp.ensembl.org`:

| File | Bytes |
|---|---|
| `data/reference/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz` | 881,964,081 |
| `data/reference/Homo_sapiens.GRCh38.113.gtf.gz` | 64,141,785 |

Both are decompressed in place; `pyfaidx` builds the `.fai` index on first use. Used for
spacer mapping (`scripts/chromatin/map_guides.py`) and TSS annotation
(`scripts/chromatin/annotate_tss.py`).

### 5. CpG islands

UCSC hg38 `cpgIslandExt`, 717,984 bytes, to `data/reference/cpgIslandExt.txt.gz`. Read by
`scripts/chromatin/02_extract_guide_features.py`.

### 6. Gene sets

MSigDB release 2025.1.Hs, human symbols, to `data/reference/msigdb/`
(`data/raw/msigdb` is a symlink to it):

| File | Collection |
|---|---|
| `h.all.v2025.1.Hs.symbols.gmt` | Hallmark - the primary basis |
| `c2.cp.reactome.v2025.1.Hs.symbols.gmt` | Reactome |
| `c3.tft.gtrd.v2025.1.Hs.symbols.gmt` | TF targets (GTRD) |
| `c5.go.bp.v2025.1.Hs.symbols.gmt` | GO biological process |

Hallmark is the basis used throughout; the other three exist to test whether that choice
drives the result (`scripts/responses/15_programme_sums_alt.R`,
`16_agreement_altsets.py`, outputs in `results/responses/altsets/`).

### 7. External replication dataset

scPerturb, Zenodo [10.5281/zenodo.13350497](https://doi.org/10.5281/zenodo.13350497):

| File | Bytes |
|---|---|
| `data/external/scperturb/PapalexiSatija2021_eccite_RNA.h5ad` | 147,215,278 |

Passed as a command-line argument to `scripts/responses/20_export_h5ad_frozen.py`, which
puts it through the same frozen-export method as the project's own data; outputs in
`results/responses/papalexi/`, read by notebook 12.

## Present in the original working tree, not used here

These were downloaded during exploration. No committed script references them and no
results directory derives from them, so `fetch_data.sh` does not retrieve them:

- `data/external/replogle2022/` - 25 GB (`K562_gwps_raw_singlecell_01.h5ad` 61 GB
  uncompressed on disk, `K562_essential_raw_singlecell_01.h5ad`, `K562_gwps_raw_bulk_01.h5ad`)
- six further scPerturb h5ad files (AdamsonWeissman2016 x3, DatlingerBock2017,
  FrangiehIzar2021_RNA, TianKampmann2021_CRISPRi)

## Derived, not downloaded

`data/interim/K562_Day14_CRISPRi/` - the sparse cells-by-genes export (CSC triplet binaries
plus `cells.csv` and `genes_all.csv`, ~1.9 GB) that notebooks 01-09 read through
`src/ogfg/io.py`. Produced by `scripts/01_convert_rds.R` from the raw `.Rds`; run that
after `fetch_data.sh`.
