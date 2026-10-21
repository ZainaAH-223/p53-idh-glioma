# Data dictionary (key tables in `matrices/`)

Scores are **mean z-scores**: each gene (or site) is z-scored across the tumours of that cohort, then averaged. Units are standard deviations, relative to the cohort; they are not comparable across cohorts. IDH/TP53 flags are 1/True = mutated.

## `p53_proxy_case_table_with_modules.csv` — CPTAC GBM, one row per case (75)
| Column | Meaning |
|---|---|
| (index) | CPTAC case ID (`C3L-…`, `C3N-…`) |
| `me3_k181` | ME3 K181 acetylation (TMT log ratio) |
| `pg3` | 3-phosphoglycerate (metabolome, log2 intensity) |
| `hist_idx` | Histone acetylation index: mean z of all histone acetyl-sites observed (H1, H2A, H2B, H3, H4 families) |
| `hist_nsites` | Number of histone sites observed in that case |
| `p53_score` | 15-gene p53 target score (RNA) |
| `tp53_mut`, `idh_mut` | TP53: non-silent MAF mutation (18). IDH: CPTAC multi-omic subtype label "IDH mutant" (`all_subtypes.v5.1.tsv`, 6 tumours, all 2-HG-high); the MAF hotspot call alone finds 3 |
| `immune`, `vascular`, `normal_brain` | Tissue-composition RNA scores |
| `prolif` | Proliferation RNA score |
| `mod_canon` | Canonical module: CDKN1A, MDM2, BAX, BBC3, PMAIP1, GADD45A |
| `mod_metab` | Metabolic module, **broad 11-gene set** (TIGAR/C12orf5, SCO2, GLS2, SESN1, SESN2, RRM2B, FDXR, TP53I3, PANK1, LPIN1, ALDH4A1) — differs from the 5-gene Track B set; to be harmonised in Milestone 2 |

## `tcga_p53_idh_table_with_clinical.csv` — TCGA GBMLGG, one row per tumour (657)
| Column | Meaning |
|---|---|
| (index) | TCGA patient barcode (`TCGA.06.0125`) |
| `idh`, `tp53` | Gene-level mutation flags (MutSig2CV) |
| `p53_all` | 15-gene p53 score |
| `mod_canon`, `mod_metab` | Canonical (6) and broad metabolic (11) modules |
| `prolif` | Proliferation score |
| `age` | Age at diagnosis (years) |
| `male` | 1 = male |
| `gbm` | 1 = GBM cohort, 0 = LGG cohort |
| `histological_type` | Original TCGA histology (WHO 2007) |
| `idh_i`, `tp_i` | Integer versions of the flags |

## `selectivity_versions.csv` — TCGA, TP53-wild-type (n = 359)
One row per gene-set version. Prefixes: `c_` canonical, `m_` metabolic, `con_` contrast (canonical − metabolic = interaction). Suffixes: `_b` IDH coefficient, `_lo`/`_hi` 95% CI, `_p` p-value. Model: OLS with HC3, adjusted for GBM flag, age, sex, proliferation, neuronal content.

## `per_gene_prespecified.csv`
`gene`, `arm`, `b` (adjusted IDH effect on the gene's z-score), `lo`, `hi`, `p`. `C12orf5` = TIGAR.

## `tp53wt_scores_for_fig.csv`
Per tumour: `IDH`, `pro`, `neu`, `canonical`, `metabolic` (5-gene pre-specified), `metabolic_slc_corr` (SLC7A11 sign-flipped).

## `cptac_histone_p53_robustness.csv`
`check` (group), `variant`, `rho` (Spearman or partial correlation), `p`, `n`.

## `tcga_confounding_checks.csv`
`model`, `outcome` (`can`, `met`, `con`), `n`, `IDH_effect`, `p`.

## `genomewide_idh_effect_tp53wt.csv` / `gsea_hallmark_idh_tp53wt.csv`
Per gene: adjusted IDH effect (`beta`, z units) and HC3 t-statistic (`t`, used for ranking). GSEA: gseapy prerank output (`Term`, `NES`, `NOM p-val`, `FDR q-val`, `Lead_genes`).

## Other tables
`cohort_sample_index.csv` (every sample across studies, IDs scoped by `study_id`), `cptac_matched_samples.csv` and `cptac_aliquot_sample_map.csv` (aliquot ↔ case), `cptac_sample_audit.*` (inclusions/exclusions). Large matrix: `cptac_matched_sample_feature_matrix.csv` — rows = cases, columns `acetyl:<GENE>:<RefSeq>:<site>` (TMT log ratio) and `metabolite:<name>`.
