# Cluster setup and guide mapping — methods note

Phase 1 of the chromatin/enhancer track of the CBIO7102 Perturb-seq project.
All work ran on the MBZUAI student-lab cluster (`ssh:cluster`, login node
`login-student-lab.mbzu.ae`). The project root on Lustre is

    /l/users/n.adikessavane/projects/crispri_perturbseq

Nothing that existed in that tree before this work was modified, moved or deleted.
All new output is confined to `envs/chromatin-venv/`, `data/reference/`,
`results/chromatin/`, `scripts/chromatin/` and `logs/`.

---

## 1. Analysis environment

This host has **no conda, mamba or micromamba**, and `python3 -m venv` fails
because `ensurepip` is not installed. The environment was therefore built as:

```bash
/usr/bin/python3 -m venv --without-pip \
    /l/users/n.adikessavane/projects/crispri_perturbseq/envs/chromatin-venv
curl -sSL -o get-pip.py https://bootstrap.pypa.io/get-pip.py
envs/chromatin-venv/bin/python get-pip.py          # -> pip 26.2.1
envs/chromatin-venv/bin/pip install pandas numpy scipy statsmodels pyranges \
    pyBigWig pyahocorasick pyfaidx matplotlib seaborn requests
```

Python 3.12.3. All eleven packages import; exact versions and the verbatim
`pip freeze` are in `results/chromatin/env_manifest.txt`.

R is system R 4.3.3 at `/usr/bin/R`. **Seurat and SeuratObject are both absent**
and are not required. The Rds is read through stored attributes only, reusing the
`map_names()` helper verbatim from the existing `scripts/02_preliminary_audit.R`.
An initial reimplementation that used `colnames()`/`rownames()` on the assay's
`features` attribute failed with `unable to find required package 'SeuratObject'`,
because those generics dispatch on the stored S4 `LogMap`; the attribute-only
helper (`attr(z,'dimnames')`, `attr(z,'dim')`, strip attributes, index the logical
matrix) avoids all S4 dispatch. Verified on `data/raw/K562_Day14_CRISPRi.Rds`:

* cell count 111,899; metadata columns 6 (`orig.ident`, `nCount_RNA`,
  `nFeature_RNA`, `percent.mt`, `Guide`, `modality`)
* assays: `RNA`, class `Assay5`, **assay layer names: `counts`** only
* `counts` is a `dgCMatrix`, 30,282 features x 111,899 cells, dimnames mapped
* 95 unique `Guide` labels

Script: `scripts/chromatin/01_verify_attr_read.R`; log
`results/chromatin/r_attr_read_check.log`.

## 2. Reference data

Downloaded on the login node with `curl` from Ensembl release 113 — the release
CRISPick was run against for library design (March 2024, GRCh38 / Ensembl v.113).

| file | URL |
|---|---|
| `Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz` | `https://ftp.ensembl.org/pub/release-113/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz` |
| `Homo_sapiens.GRCh38.113.gtf.gz` | `https://ftp.ensembl.org/pub/release-113/gtf/homo_sapiens/Homo_sapiens.GRCh38.113.gtf.gz` |
| FASTA checksums | `https://ftp.ensembl.org/pub/release-113/fasta/homo_sapiens/dna/CHECKSUMS` |
| GTF checksums | `https://ftp.ensembl.org/pub/release-113/gtf/homo_sapiens/CHECKSUMS` |

GTF header records `genome-build GRCh38.p14`, `genome-build-accession
GCA_000001405.29`, `genebuild-last-updated 2024-07`.

Integrity: Ensembl publishes BSD `sum` values. Both downloads reproduce them
exactly — `22450 861294` for the FASTA `.gz` and `44004 62639` for the GTF `.gz`.
md5 of every file (compressed, decompressed and `.fai`) is recorded in
`env_manifest.txt`. Both archives were decompressed in place (the `.gz` originals
are kept) and the FASTA was indexed with **pyfaidx 0.9.0.4** (`Faidx(fa)` →
`.fa.fai`, 194 contigs, chr1 rlen 248,956,422).

**Chromosome naming, verified before any interval work.** The FASTA has 194
contigs named `1..22, X, Y, MT` plus unplaced scaffolds (`KI270728.1`,
`GL000225.1`, …); the GTF `seqname` column uses the identical vocabulary. There is
therefore **no naming mismatch between the two sources**, and no conversion was
applied. The project standardises on **bare Ensembl names**.
Conversion rule, for the UCSC/ENCODE files that Phase 2 will need:
`ucsc = 'chr' + ensembl`, with the single exception `MT -> chrM` (inverse:
`ensembl = ucsc.removeprefix('chr')`, `chrM -> MT`).

## 3. Guide mapping (exact, genome-wide)

Input: the 95 parsed spacers in `results/preliminary_audit/guide_annotation.csv`
(85 targeting + 10 intergenic controls, every sequence exactly 20 nt, all 95
sequences distinct).

`scripts/chromatin/map_guides.py` builds **one `pyahocorasick` automaton over 190
patterns** — each 20-mer plus its reverse complement — and streams the primary
assembly one contig at a time (`iter_contigs()` yields a single contig's sequence;
the whole genome is never resident). Uppercased before search. Matching is exact;
no approximate, mismatch-tolerant or seed-only search is used anywhere.

For every hit the script records `guide_id`, `chrom`, 1-based inclusive
`start`/`end`, `strand`, the protospacer midpoint (half-integer centre of the
20 nt protospacer, e.g. `56451621.5`), the **3 nt immediately 3′ of the
protospacer on that strand** (`pam_3prime_3nt`) and `pam_is_ngg`. For a forward
pattern match the PAM window is genomic `end+1..end+3`; for a reverse-complement
match it is the reverse complement of genomic `start-3..start-1`. The dCas9
binding footprint is taken to be the protospacer interval itself.

`n_exact_matches` counts all exact occurrences (either strand, any PAM);
`n_exact_matches_ngg` restricts to NGG-adjacent ones; `uniquely_mapped` is
`n_exact_matches_ngg == 1`.

**Result — reported in full, nothing dropped:**

| outcome | guides |
|---|---|
| 0 exact matches | 0 |
| exactly 1 exact match | **95** |
| more than 1 exact match | 0 |
| 0 NGG-adjacent matches | 0 |
| exactly 1 NGG-adjacent match | **95** |
| more than 1 NGG-adjacent match | 0 |
| `uniquely_mapped == True` | **95 / 95** |

Every one of the 95 spacers has exactly one exact occurrence in the whole primary
assembly, and that occurrence is NGG-adjacent. No hits fell on unplaced
scaffolds. No guide failed to map and none was multi-mapped, so the
"problem guide" list is empty. Chosen-hit PAMs: CGG 40, GGG 23, AGG 19, TGG 13.
Strands: 47 `+`, 48 `-`. Chromosomes used: 1, 2, 3, 4, 5, 6, 7, 8, 10, 12, 13,
16, 17, 18, 19, 20, 22, X.

Outputs: `results/chromatin/guide_coordinates.csv` (one row per guide) and
`results/chromatin/guide_all_exact_hits.csv` (one row per genomic hit; 95 rows,
i.e. one per guide). Log: `results/chromatin/map_guides.log`.

## 4. Position relative to transcription units

`scripts/chromatin/annotate_tss.py` parses the Ensembl 113 GTF (387,944
transcripts over 78,932 genes) and takes a TSS per **transcript** (`start` for
`+`-strand, `end` for `-`-strand transcripts).

Sign convention, applied everywhere: **offset > 0 means the protospacer midpoint
lies downstream of the TSS in the direction of transcription of the gene being
measured against**, i.e. `offset = mid - tss` for a `+`-strand gene and
`offset = tss - mid` for a `-`-strand gene. Offsets are rounded to the nearest
integer bp (the midpoint is a half-integer).

Per guide the table records: the offset to *every* annotated TSS of the labelled
target gene (`offsets_to_all_target_tss`, as `transcript_id:offset`); the offset,
absolute distance, position and transcript of the single nearest target TSS; the
nearest TSS of *any* gene with that gene's name, Ensembl id, biotype, transcript,
strand and signed offset; guide orientation relative to the target transcript's
strand (sense if the protospacer strand equals the transcript strand, else
antisense) and the same relative to the nearest-any transcript; whether any gene
**other than the label** has a TSS within 1000 bp, how many, and which
(`gene(biotype,strand)±offset`); and an explicit
`label_vs_nearest_gene_disagreement` flag with a free-text note.

All 25 target labels resolved to an Ensembl 113 `gene_name` by exact match —
including `IFT25`, which is a current Ensembl 113 gene name, so no alias mapping
was needed (the curated `ALIAS` dict in the script stayed unused).

Findings:

* All 85 targeting guides sit within **194 bp** of a TSS of their labelled gene
  (range −40 to +194 bp, median +26 bp) — consistent with a CRISPick CRISPRi
  design window. None is further than 500 bp from its target TSS.
* Orientation vs the target transcript: 52 sense, 33 antisense.
* **48 of 85** targeting guides are within 1 kb of the TSS of a gene other than
  their label (mostly divergent lncRNAs, but also `NUDT21`, `SQSTM1`, `SPATA1`,
  `SLC25A32`, `LIAS`, `LRRC42`, `RHBDF1`). This is the direct cis-neighbour
  exposure list for Phase 2.
* **4 label-vs-nearest-gene disagreements**, all four `NDUFV2` guides
  (G054, G055, G056, G057): the nearest annotated TSS is the lncRNA
  `ENSG00000265257` (at +16, +18, +14 and −12 bp) rather than `NDUFV2` itself
  (at 52, 56, 52 and 26 bp). The lncRNA TSS is 37 bp from the `NDUFV2` TSS on the
  same strand, so this is a shared-promoter artefact of taking the nearest
  transcript TSS, not a mislabelled guide.
* The 10 intergenic controls are genuinely intergenic: nearest TSS of any gene is
  1,166 bp (G037) to 124,232 bp (G038) away, and none is within 1 kb of any TSS.

### Shared and bidirectional promoters

Every gene pair in which at least one member is one of the 25 targets and whose
annotated transcript TSSs come within 2 kb, on either strand:
**27 pairs** (`results/chromatin/shared_promoters.csv`), classified as
`divergent_bidirectional` (opposite strands, transcribing away from each other),
`convergent` or `tandem_same_strand`. 19 of the 27 are divergent bidirectional.
**Ten** pairs involve a second protein-coding gene. Seven of them sit within 1 kb: `GNG5`–`SPATA1` (27 bp),
`MGAT4B`–`SQSTM1` (64 bp), `RPL9`–`LIAS` (73 bp), `OGFOD1`–`NUDT21` (170 bp),
`DCAF13`–`SLC25A32` (176 bp), `IFT25`–`LRRC42` (378 bp), `MPG`–`RHBDF1` (652 bp).
The remaining three fall between 1 and 2 kb: `SPAG7`–`CAMTA2` (1,264 bp),
`TMSB10`–`TRABD2A` (1,352 bp) and `ETHE1`–`ZNF575` (1,695 bp).

### OGFOD1 / NUDT21 positive control — reproduced

The preprint's 222 bp figure **is reproduced**. `OGFOD1` (`+` strand, 11
transcripts, 9 distinct TSSs) and `NUDT21` (`−` strand, 7 transcripts, 7 distinct
TSSs) form a divergent bidirectional promoter on chromosome 16. The full set of
pairwise TSS–TSS distances is

    170, 172, 173, 182, 189, 191, 192, 201, 203, 205, 208, 211, 222, 224, 230,
    637, ... , 22917

so **222 bp is present** among the annotated TSS pairs. The *minimum* pairwise
distance is 170 bp, between `OGFOD1` transcript `ENST00000569802` (TSS
56,451,521) and `NUDT21` transcript `ENST00000567110` (TSS
56,451,351); `shared_promoters.csv` reports that minimum. The 222 bp
value corresponds to a different transcript pair in the same promoter. All three
`OGFOD1` guides present in this object (G058, G059, G060) are 46–60 bp downstream
of the nearest `OGFOD1` TSS *and* 256–270 bp upstream of the `NUDT21` TSS, i.e.
inside the shared promoter — the mechanism the preprint invokes for the OGFOD1
depletion phenotype.

### Guide counts per target in this object

Note for downstream work: the CRISPRi object does **not** carry four guides for
every target. Observed counts are 4 guides for 16 genes, 3 for `AKT2`, `CNIH4`,
`MOSMO`, `OGFOD1`, `PYGB`, `UBE2E1`, and 1 for `DCAF13`, `NAMPT`, `RPL9`. This is
a property of the metadata `Guide` column as stored, not of the mapping.

## 5. Slurm submission

Environment build and the two reference downloads ran on the login node
(downloads only). All compute ran through Slurm. The mapping + annotation job
script header was exactly:

```bash
#SBATCH --partition=ws-ia
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=04:00:00
```

No `--account` is required on this cluster. The job ran, in order:
`Rscript 01_verify_attr_read.R`; the pyfaidx index build; `map_guides.py`;
`annotate_tss.py`; then copied its CSVs, logs and scripts into
`results/chromatin/` and `scripts/chromatin/`. It exited 0. A first submission of
the same job failed at step 1 (exit 1) on the `SeuratObject` S4 dispatch described
in section 1; the fix was to use the audit script's `map_names()` verbatim.

## 6. Reproducing this from scratch

```bash
P=/l/users/n.adikessavane/projects/crispri_perturbseq
# 1. env
/usr/bin/python3 -m venv --without-pip $P/envs/chromatin-venv
curl -sSL https://bootstrap.pypa.io/get-pip.py -o /tmp/get-pip.py
$P/envs/chromatin-venv/bin/python /tmp/get-pip.py
$P/envs/chromatin-venv/bin/pip install -r <(grep -A100 '^## pip freeze' \
    $P/results/chromatin/env_manifest.txt | tail -n +2)
# 2. reference
cd $P/data/reference
curl -sSLO https://ftp.ensembl.org/pub/release-113/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz
curl -sSLO https://ftp.ensembl.org/pub/release-113/gtf/homo_sapiens/Homo_sapiens.GRCh38.113.gtf.gz
sum *.gz          # must give 22450 861294 and 44004 62639
gunzip -k *.gz
# 3-4. map and annotate (sbatch the header in section 5)
$P/envs/chromatin-venv/bin/python $P/scripts/chromatin/map_guides.py \
  --guides $P/results/preliminary_audit/guide_annotation.csv \
  --fasta $P/data/reference/Homo_sapiens.GRCh38.dna.primary_assembly.fa \
  --out-hits guide_all_exact_hits.csv --out-per-guide guide_coordinates.csv
$P/envs/chromatin-venv/bin/python $P/scripts/chromatin/annotate_tss.py \
  --guides guide_coordinates.csv \
  --gtf $P/data/reference/Homo_sapiens.GRCh38.113.gtf \
  --out-tss guide_tss_annotation.csv --out-promoters shared_promoters.csv
```

## 7. Guides that failed to map uniquely

**None.** All 95 of 95 guides have exactly one exact, NGG-adjacent occurrence in
the GRCh38 primary assembly.
