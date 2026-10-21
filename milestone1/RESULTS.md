# Where every reported number comes from

All numbers reproduce exactly from `run_milestone1.sh` (verified 2026-10-21; Track B logs and model tables byte-identical; result tables identical to machine precision).

## Slide 6 — Datasets
| Number | Source |
|---|---|
| CPTAC 75 matched tumours; 13,556 / 15,027 acetyl-sites; 134 metabolites | `matrices/build_summary.txt`, `matrices/cptac_sample_audit.md` |
| CPTAC 6 IDH-mutant (subtype label, 2-HG-high), 18 TP53-mutant | `matrices/p53_proxy_case_table_with_modules.csv` (`idh_mut`, `tp53_mut`) |
| 0 TP53 acetyl-sites | no `TP53-K…` rows in `data/raw/cptac_gbm_linkedomics/HS_CPTAC_GBM_acetylome_mssm_site.cct` (13,556 sites); `week1-4_pdc/pdc245_tp53_acetylK.csv` is header-only |
| TCGA 654 with clinical, 427 IDH-mutant, 295 TP53-mutant | `matrices/tcga_p53_idh_table_with_clinical.csv` |

## Slide 7 — TCGA (TP53-wild-type, n = 359, 183 IDH-mutant)
| Number | Value | Source |
|---|---|---|
| Canonical IDH effect | −0.38 [−0.52, −0.23], p = 3e-7 | `track_b/results_v1_1/replicate_tcga/trackB_replicate_log.txt`; `matrices/selectivity_versions.csv` row 1 |
| Metabolic IDH effect | −0.48 [−0.60, −0.36], p = 2e-15 | same |
| Interaction (pre-specified) | +0.10, p = 0.16 → PARTIAL | same |
| SLC7A11 sign corrected (post hoc) | −0.29, p = 6e-4 | `selectivity_versions.csv` row 2 |
| Broad 11-gene set (exploratory) | −0.31, p = 2e-7 | row 3 |
| 3KR-validated genes only (post hoc) | −0.01, p = 0.96 | row 4 |
| TIGAR −1.21, SLC7A11 −0.97, CDKN1A +0.26 | per gene | `matrices/per_gene_prespecified.csv` |
| Asma's run −0.40 (n = 347) | her own files/covariates | Asma's results (not in this repo) |
| v1.0 on the same files: canonical −0.38, metabolic −0.30 (TIGAR missing), interaction −0.84 | audit trail | `track_b/results/v1_0_tcga/` |

## Slide 8 — CPTAC (75 tumours)
| Number | Value | Source |
|---|---|---|
| Histone index vs canonical | ρ = −0.53, p = 1e-6 | `matrices/cptac_histone_p53_robustness.csv` (row "Main") |
| IDH-wild-type only | ρ = −0.53 (n = 69) | same |
| Adjusted for immune/vascular/brain | partial r = −0.34, p = 0.003 | same |
| Bootstrap CI, leave-one-out | −0.69 to −0.34; −0.57 to −0.51 | printed by `analyze_cptac_robustness.py` |

## Slide 9 — already-checked feasibility
| Number | Source |
|---|---|
| G-CIMP-low TP53-wt = 3; IDH-mutant deaths = 16 | Asma's Track A run (cBioPortal labels / survival) — not in this repo |

## Milestone 2 previews (not on slides)
| Result | Source |
|---|---|
| Oligodendroglioma-like covariate: canonical −0.37 | `matrices/tcga_confounding_checks.csv` |
| + immune/EMT/inflammation/hypoxia: canonical −0.05 (p = 0.49) | same |
| Hallmark p53 pathway NES −1.44 (FDR 0.035); top: IFN-γ, EMT NES ≈ −2.5 | `matrices/gsea_hallmark_idh_tp53wt.csv` |
