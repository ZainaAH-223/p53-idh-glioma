# Analysis contract (Milestone 1) and what changes in Milestone 2

## Pre-specified (fixed in `track_b/` before the TCGA run)
| Item | Definition |
|---|---|
| Canonical arm (acetylation-dependent, lost in 3KR) | CDKN1A, MDM2, BAX, BBC3, PMAIP1, GADD45A |
| Metabolic arm (retained in 3KR) | SLC7A11, TIGAR (= C12orf5), GLS2, SESN1, SESN2 — all averaged with a **plus** sign |
| Proliferation covariate | MKI67, PCNA, TOP2A, MCM2, MCM3, MCM7, RRM2, TYMS, CCNB1 |
| Neuronal-content covariate | SNAP25, SYT1, RBFOX3, NEFL, NEFM, SYN1, GAD1, SLC17A7 (RBFOX3 absent in TCGA) |
| Score | z-score each gene across tumours, then mean |
| Population | TP53-wild-type tumours only |
| Model | OLS, HC3 robust SE; covariates age, sex, grade (GBM/LGG), proliferation, neuronal |
| Selectivity test | per-tumour contrast (canonical − metabolic) regressed on IDH with the same covariates (v1.1) |
| Gate | P1.1 canonical lower; P1.2 interaction negative and significant; P1.3 |β| ≥ 0.20; P1.4 canonical > metabolic → PASS / PARTIAL / FAIL / UNINTERPRETABLE (< 5 IDH-mutant) |
| Contract hash | v1.0 `957cbb7d6fed`; v1.1 `2e5334150c1b` |

## Milestone 1 verdict
TCGA: **PARTIAL** — canonical output lower (−0.38), selectivity not supported (+0.10, p = 0.16). CPTAC: **UNINTERPRETABLE** (1 IDH-mutant TP53-wild-type tumour by MAF hotspot call).

## Known issues found after the run (independent audit, 2026-10-21)
| # | Issue | Effect | Status |
|---|---|---|---|
| 1 | v1.0 stacked interaction model constrains covariate slopes across modules | interaction −0.84 instead of the true −0.08 | Fixed in v1.1 |
| 2 | v1.0 upper-cases gene names → `C12orf5` (TIGAR) silently dropped | metabolic −0.30 instead of −0.48 | Fixed in v1.1 |
| 3 | SLC7A11 is p53-**repressed** but averaged with a plus sign | selectivity flips: +0.10 → −0.29 | **Lock sign rule before Milestone 2** |
| 4 | Selectivity depends on gene list (5 vs 11 vs 3KR-only) | +0.10 / −0.31 / −0.01 | **Lock gene list before Milestone 2** |
| 5 | `grade` is a cohort flag; all IDH-mutant TP53-wt tumours are LGG | IDH effect identified within LGG only | Use WHO 2021 types in Milestone 2 |
| 6 | Canonical score correlates with immune/stromal content; IDH-mutant tumours are less inflamed | canonical effect → −0.05 after immune/EMT/hypoxia adjustment | Milestone 2: p53-specific targets, GSEA, single-cell |
| 7 | CPTAC `mod_metab` uses the 11-gene set, TCGA Track B uses the 5-gene set | not comparable across cohorts | Harmonise in Milestone 2 |
| 8 | v1.1 hotspot IDH filter only applies to MAF input | TCGA calls are gene-level | Documented |
| 9 | CPTAC histone index is driven by H2A/H2B sites; H3/H4 null | interpretation, not robustness | Documented |

## Milestone 2 rule-locking (to be agreed in writing before any re-run)
1. Gene lists from evidence independent of the IDH comparison: 3KR/4KR literature, plus genes that fall with *TP53* mutation within IDH-wild-type tumours.
2. Sign rule: p53-repressed targets (e.g. SLC7A11) are multiplied by −1 before averaging.
3. One gene list for both cohorts.
4. New contract version + hash; both partners print the same hash.
