# Phase 2 — rebuild of the frozen response representation

CBIO7102 extension of Drepanos et al. 2026 (bioRxiv 10.64898/2026.07.04.736492).
Everything below was recomputed from the raw `.Rds` objects on the MBZUAI student-lab
cluster. No file already in the project tree was modified, moved or deleted.

## 1. Inputs, releases, checksums

| input | bytes | md5 | source |
|---|---|---|---|
| `data/raw/K562_Day14_CRISPRi.Rds` | 515,042,231 | `f10aec2b5bc05094d804f9533d26e345` | already in project (Zenodo record 21282294) |
| `data/raw/K562_Day14_CRISPRko.Rds` | 541,837,996 | `2b5ca12acf94e6f4f0e5f2a9bf59ac41` | downloaded this run, `https://zenodo.org/api/records/21282294/files/K562_Day14_CRISPRko.Rds/content` |
| `data/reference/msigdb/h.all.v2025.1.Hs.symbols.gmt` | 48,689 | `ccb79604c80d66bc5990b27f1c68d23d` | `https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2025.1.Hs/h.all.v2025.1.Hs.symbols.gmt` |
| `data/external/sceptre/d14_K562_CRISPRi_SCEPTRE_results.csv` | 297,313,677 | `f2a816469aa64f2ca6973d51decc4ade` | Zenodo record 21136747 (DOI 10.5281/zenodo.21136747, published 2026-07-02) |
| `data/external/sceptre/d14_K562_CRISPRko_SCEPTRE_results.csv` | 308,538,769 | `5e3667b876182a987342213142dee811` | same record (downloaded, not used in this phase) |

**Hallmark release used: MSigDB 2025.1.Hs, human gene-symbol GMT, collection H, 50 sets —
the release the project froze.** No substitution was needed. Both `.Rds` md5s were verified
identical before and after every read; the objects were opened read-only.

Software: R 4.3.3 (`/usr/bin/R`) with `Matrix` only — Seurat and SeuratObject are not
installed and were not needed; the Seurat5 object is read through its stored attributes
(`attr(x,'meta.data')`, `attr(x,'assays')`) with the `map_names()` helper taken verbatim
from `scripts/02_preliminary_audit.R`. Analysis in Python 3.12.3 from
`envs/chromatin-venv` (pandas 3.0.6, numpy 2.5.3, scipy). Slurm partition `ws-ia`,
4 CPU / 96 GB, single job, wall ~55 min.

**Seed: 20260930**, used both for the R control-pool partition and for the NumPy
resampling generator (`np.random.default_rng(20260930)`, targets visited in alphabetical
order so the stream is reproducible).

## 2. The frozen method as implemented

1. **Normalisation.** `y_cg = log(1 + 1e4 * x_cg / L_c)`, with `L_c` the UMI sum over
   **all** 30,282 genes of the RNA `counts` layer (CRISPRko: 30,519), not over the genes
   used downstream. All `L_c > 0`.
2. **Gene filter.** A gene is retained if it is detected (count > 0) in at least 1 % of
   the **calibration** control cells.
3. **Programmes.** The 50 Hallmark sets; a cell's programme score is the **mean** of `y`
   over that programme's measured members. For each target under study the target gene
   itself is removed from every programme (`n_eff = n_measured − 1` where it is a member)
   and reported separately. A programme is retained if `n_eff ≥ 10` and the calibration
   control SD is non-zero.
4. **Per-programme response.** `z_p = (mean_perturbation − mean_control) / SD_calibration`,
   where `SD_calibration` is the SD of the **cell-level** programme score across
   calibration control cells. An effect size in control-cell SD units, not a z-test.
   `mean_control` is the construction pool.
5. **Magnitude** = Euclidean norm of `z`; **composition disagreement** = `1 − cosine`.
6. **Target knockdown.** Mean of normalised expression **before** log1p (`1e4·x/L`), then
   `log2` of the ratio of means against calibration controls; the detection fraction
   (share of the guide's cells with a non-zero target count) is recorded alongside.
7. **Control pools.** The intergenic control cells are split into three disjoint pools —
   calibration (measurable genes, SDs, thresholds), construction (baseline for building
   responses), evaluation (baseline for assessing them). The split is stratified **within
   each of the 10 control guides**: the guide's cells are shuffled and dealt round-robin
   to the three pools with a per-guide randomised starting phase, so each pool carries
   essentially the same guide composition. One partition, fixed by the seed, is used for
   every comparison in both modalities.
8. **`same` / `other` / `E`.** Per resample and per guide, 120 of the guide's cells are
   drawn without replacement and split into a 60-cell **construction** sample and a
   disjoint 60-cell **reference** sample. `v_con` is built against the construction
   control mean, `v_ref` against the evaluation control mean, both divided by the
   calibration SD. `same = 1 − cos(v_con[g], v_ref[g])`; `other` averages
   `1 − cos(v_con[g], v_ref[g'])` over the other guides `g'` of the same target;
   `E = other − same`. 100 resamples; both the mean and the median over resamples are
   reported.

## 3. Cell and gene counts at every step

### CRISPRi (K562 day 14)

| step | value |
|---|---|
| cells in the object | **111,899** |
| genes in the RNA `counts` layer | 30,282 |
| guide labels observed | **95** (85 targeting + 10 `INTERGENIC_CONTROL`) |
| unparseable guide labels | 0 |
| target genes represented | 25 |
| intergenic control cells | **15,188** |
| control pool — calibration | **5,062** |
| control pool — construction | **5,063** |
| control pool — evaluation | **5,063** |
| genes retained (≥1 % of 5,062 calibration cells) | **11,803** |
| targets with exactly 4 distinct spacers | **16** |
| cells in the 16-target panel + controls | **91,135** |
| programmes retained per target | 50 of 50, for every target |

The 16 four-guide targets, derived from the data (4 distinct 20-nt spacers, 4 labels, no
shared spacers): COTL1, CTBP1, EPB41L2, ETHE1, GNG5, IFT25, MGAT4B, MPG, NDUFV2, PDHA1,
RPL29, SH3KBP1, SPAG7, STK24, TMED4, TMSB10 — identical to the notebooks' list.

No QC gate was applied: the frozen method does not define one, and the
`111,899 → 91,135` step is entirely the panel-plus-controls restriction. The `modality`
metadata column was **not** used for filtering (it labels some CRISPRi guides `CRISPRko`);
it is carried through as `modality_field` for inspection only.

### CRISPRko (K562 day 14, specificity control)

| step | value |
|---|---|
| cells in the object | 97,458 |
| genes in the RNA `counts` layer | 30,519 |
| guide labels observed | 97 (87 targeting + 10 intergenic) |
| intergenic control cells | 12,426 |
| control pools (calibration / construction / evaluation) | 4,142 / 4,142 / 4,142 |
| genes retained (≥1 % of 4,142 calibration cells) | 12,329 |
| targets with exactly 4 distinct spacers | 18 |
| cells in its own 18-target panel + controls | 86,452 |

**Comparable targets: 12**, determined from the data as the intersection of the two
four-guide sets — CTBP1, EPB41L2, ETHE1, GNG5, IFT25, MGAT4B, MPG, PDHA1, SH3KBP1, STK24,
TMED4, TMSB10. The four targets that are four-guide in CRISPRi but not in CRISPRko are
COTL1, NDUFV2, RPL29 and SPAG7 (3 guides each in CRISPRko), exactly as the brief
anticipated. CRISPRko additionally reaches four guides for AKT2, CNIH4, MOSMO, OGFOD1,
PYGB and UBE2E1, which are not four-guide in CRISPRi and are therefore outside the
comparable set.

### Cross-modality harmonisation (notebook 09 convention)

Programme membership for the harmonised comparison is restricted to genes that pass the
1 % calibration-control filter **in each modality separately**: 11,803 ∩ 12,329 =
**11,699 common genes**. Control means are subtracted **separately per modality** (each
modality's own construction pool), and the common per-coordinate scale is
`sqrt((var_CRISPRi + var_CRISPRko) / 2)` of the two within-modality calibration-control
variances. A programme enters the harmonised comparison only if `n_eff ≥ 10` and the
control SD is non-zero in **both** modalities; all 50 qualified for all 12 targets.

## 4. How close the rebuild came to the notebooks

| quantity | notebook | this rebuild | difference |
|---|---|---|---|
| cells in the full object | 111,899 | **111,899** | 0 |
| 16-target panel + controls | 91,135 | **91,135** | 0 |
| intergenic control cells | 15,188 | **15,188** | 0 |
| the 16 four-guide targets | listed 16 | identical 16 | none |
| PDHA1 `E` | ≈ 0.194 | 0.1975 (median 0.1775) | +0.004 |
| PDHA1 `same` | ≈ 0.440 | 0.4425 (median 0.4379) | +0.003 |
| CTBP1 `E` | ≈ 0.087 | 0.0885 (median 0.0840) | +0.002 |
| CTBP1 `same` | ≈ 0.345 | 0.3412 (median 0.3375) | −0.004 |
| RPL29 `E` | ≈ −0.001 | 0.0029 (median 0.0085) | +0.004 |
| MPG `E` | ≈ 0.246 | 0.2733 (median 0.3199) | +0.027 |
| MPG `same` | ≈ 0.817 | 0.7994 (median 0.7719) | −0.018 |
| targets with `same` > 0.75 | 12 of 16 | **12 of 16** | 0 |
| CTBP1-g4 `same` | ≈ 0.157 | 0.1663 | +0.009 |
| CTBP1-g4 transfer from the other three | ≈ 0.415 | 0.3966 | −0.018 |
| CTBP1-g4 reference norm | ≈ 2.376 | 2.3187 | −0.057 |
| CTBP1 g1–g3 reference norm | 1.39–1.46 | 1.351–1.449 | ≤0.04 |
| guides in the LFC table | 95 | 95 labels (85 targeting + 10 control; LFCs are reported for the 85 targeting guides) | see note |

Nothing was tuned to these values. The deterministic counts reproduce exactly. The
resampled quantities differ by ≲0.03 everywhere except MPG `E` (+0.027 on a quantity whose
resample-to-resample spread is of the same order), which is the expected consequence of two
declared differences: the notebooks reserve 40 % of each guide's cells for model fitting in
notebooks 05–07, whereas this rebuild samples the 60+60 budget from all of a guide's cells,
and the control-pool partition uses seed 20260930 rather than the notebooks' own seeds. The
`same > 0.75` count, the ordering of targets, and the CTBP1-g4 outlier signature all
reproduce.

On the "95 guides": the CRISPRi object contains exactly 95 distinct guide labels, of which
85 target a gene and 10 are intergenic controls. Per-guide LFCs, programme vectors and
knockdown are reported for the 85 targeting guides; the 10 control guides define the three
baseline pools instead. Guide `g`-labels are assigned by **alphabetical spacer order within
target, within modality**, matching the notebooks' convention, and every join in this phase
is on the 20-nt spacer, never on the `g`-label.

## 5. SCEPTRE cross-check

The authors' per-guide differential-expression results are Zenodo record **21136747**
("Head-to-Head CRISPRko CRISPRi Perturb-seq: Differential Expression Analysis results",
DOI 10.5281/zenodo.21136747), a separate deposit from the `.Rds` record 21282294. The
day-14 K562 CRISPRi file has 2,573,970 rows over 85 guides and 30,282 response genes; its
`grna_id` column is already `GENE_<20-nt spacer>`, so the join to our table is on
**spacer + gene** and needs no external guide manifest.

Joined pairs: **1,003,255** (85 of 85 spacers matched; the join is limited by our 11,803
retained genes, not by the SCEPTRE side). Every joined row has `pass_qc == TRUE`.

| comparison (our `log2` ratio of means vs all intergenic controls, against SCEPTRE `log_2_fold_change`) | n pairs | Pearson r | Spearman ρ |
|---|---|---|---|
| all joined pairs | 1,000,026 | **0.910** | 0.877 |
| SCEPTRE-significant pairs only | 11,877 | **0.992** | 0.995 |
| per guide (85 guides) | 11,333–11,803 | 0.871–0.968, median 0.913 | — |

Median absolute difference across all pairs is 0.047 log2 units. Against the construction
pool instead of all controls, r = 0.883 (expected: one third of the control cells, so more
noise in the baseline). The near-unity correlation on the pairs SCEPTRE calls significant
is the meaningful check — the two pipelines agree on the effects that exist, and the looser
overall correlation is dominated by ~10^6 null pairs where both estimates are noise.

## 6. Definitions used in the deliverables, and deviations

- `lfc_log2_vs_construction` / `lfc_log2_vs_all_controls`: `log2(mean_norm_guide /
  mean_norm_control)` on **pre-log** normalised expression, i.e. the same rule the frozen
  method gives for target knockdown, applied to every retained gene. `NA` where the guide's
  mean is exactly zero (2,965 of 1,003,255 rows of the CRISPRi table, 0.3 %).
  `delta_mean_log1p_vs_construction` is the always-finite difference of mean `log(1+·)`
  values and is provided alongside.
- `per_guide_programme_vectors*.csv`: one row per targeting guide, 50 `HALLMARK_*` columns
  holding `z_p`, plus `response_norm`, `n_programmes_used`,
  `target_log2_ratio_vs_calibration`, `target_detection_fraction`, and the raw target means.
  CRISPRi median target knockdown is −3.03 log2 (range −5.45 to −0.37); CRISPRko median is
  −0.64 log2, as expected for a cutting reagent whose transcript loss is indirect.
- `guide_agreement_60_60*.csv`: `level == "target"` rows aggregate over the target's guides;
  `level == "guide"` rows give each guide's own `same`, `other`, `E`, and the mean
  construction/reference vector norms. Mean and median over the 100 resamples are both given.
- `programme_vectors_harmonised.csv`: both modalities on the common scale of §3, 12
  comparable targets × 4 guides × 2 modalities = 96 rows.

**Deviations from the brief.** None in method, release or control definition. Three things
are worth stating plainly:

1. The 60+60 samples are drawn from **all** of each guide's cells. The notebooks hold back
   40 % of each guide for model fitting in notebooks 05–07, so the resampled `same`/`other`
   values here are not expected to match to more than ~0.03, and they do not.
2. The control-pool partition uses seed 20260930, not the notebooks' seeds. Pool sizes are
   5,062 / 5,063 / 5,063.
3. `sceptre_crosscheck.csv` is the correlation summary. The full 1,003,255-row join is left
   on the cluster as `results/responses/sceptre_join_pairs.csv.gz` (22 MB) rather than
   shipped as an artifact.

No guides or targets were dropped silently. The only exclusions anywhere are: genes below
the 1 % calibration-control detection threshold (by design), the 10 intergenic control
guides from the per-guide response tables (they are the baseline), and — for the agreement
table only — targets without four distinct spacers. Every target that was skipped is named
in §3.

## 7. Absolute paths on Lustre

Project root `/l/users/n.adikessavane/projects/crispri_perturbseq`.

Scripts (new):
- `scripts/responses/10_export_frozen.R`
- `scripts/responses/11_frozen_responses.py`
- `scripts/responses/intersect_genes.py`

Deliverables:
- `results/responses/per_guide_gene_lfc.csv.gz`
- `results/responses/per_guide_programme_vectors.csv`
- `results/responses/guide_agreement_60_60.csv`
- `results/responses/per_guide_gene_lfc_crisprko.csv.gz`
- `results/responses/per_guide_programme_vectors_crisprko.csv`
- `results/responses/guide_agreement_60_60_crisprko.csv`
- `results/responses/programme_vectors_harmonised.csv`
- `results/responses/sceptre_crosscheck.csv`
- `results/responses/sceptre_join_pairs.csv.gz`
- `results/responses/responses_summary.json`
- `results/responses/responses_run_log.txt`
- `results/responses/responses_methods.md`

Intermediate export (the substrate any later phase should reuse rather than re-reading the
`.Rds`), under `results/responses/export/`:
`cells_{crispri,crisprko}.csv.gz`, `gene_detection_*.csv.gz`, `retained_genes_*.txt`,
`common_genes.txt`, `target_expr_norm_*.csv.gz`, `group_gene_mean_{norm,log1p}_*.csv.gz`,
`group_info_*.csv`, `programme_sums_{own,common}_*.csv.gz`,
`programme_info_{own,common}_*.csv`, `targets_*.csv`, `guides_*.csv`,
`export_summary_*.txt`.

New inputs fetched this run:
- `data/raw/K562_Day14_CRISPRko.Rds`
- `data/reference/msigdb/h.all.v2025.1.Hs.symbols.gmt`
- `data/external/sceptre/d14_K562_CRISPRi_SCEPTRE_results.csv`
- `data/external/sceptre/d14_K562_CRISPRko_SCEPTRE_results.csv`
- `data/external/sceptre/record21136747.json`
