# Script provenance

Run all scripts from `milestone1/`. "M1 pipeline" = run by `run_milestone1.sh` (step number). Inputs/outputs are relative to `milestone1/`.

## Build (`scripts/build/`)
| Script | Step | Reads | Writes | Purpose |
|---|---|---|---|---|
| `build_week5_matrices.py` | 1 | `data/raw/cptac_gbm/*`, Workbench, MSKCC, Ivy GAP | `matrices/cptac_matched_sample_feature_matrix.csv(.gz)`, `cptac_matched_samples.csv`, `cptac_sample_audit.*`, `cohort_sample_index.csv`, `ST00509*_*`, `build_summary.txt` | 75-case matched CPTAC acetylome + metabolome matrix; sample audit |
| `analyze_modules_tcga_ccle_glioma.py` | 5 | `p53_proxy_case_table_with_composition.csv`, CPTAC RNA, TCGA RSEM + MutSig, CCLE | `p53_proxy_case_table_with_modules.csv`, `tcga_p53_idh_table.csv`, `tcga_idh_mut_vs_wt_enzymes.csv`, `ccle_glioma_metabolite_vs_histone_marks.csv` | Canonical/metabolic module scores; TCGA IDH × TP53 table |
| `analyze_tcga_adjusted.py` | 6 | `tcga_p53_idh_table.csv`, TCGA clinical `.tsi` | `tcga_p53_idh_table_with_clinical.csv` | Adds age, sex, GBM flag, proliferation |
| `prepare_trackb_inputs.py` | 7 | TCGA RSEM, MutSig, clinical; CPTAC RNA, MAF, clinical, acetylome | `track_b/inputs/*` | Track B input files (verified byte-identical to the files used for the reported runs) |
| `make_manifest.py` / `verify_manifest.py` | — | all files | `data/MANIFEST.csv` | Write / check SHA-256 checksums (`verify_manifest.py raw` checks only downloaded data) |

## CPTAC (`scripts/cptac/`)
| Script | Step | Writes | Purpose |
|---|---|---|---|
| `analyze_p53_proxies.py` | 2 | `p53_proxy_case_table.csv`, `p53_proxy_correlations.csv` | Histone acetylation index (mean z of histone acetyl-sites), 15-gene p53 score, IDH/TP53 calls, ME3 K181 / 3-PG |
| `analyze_composition_check.py` | 3 | `p53_proxy_case_table_with_composition.csv` | Immune, vascular, normal-brain scores; partial correlations |
| `analyze_proliferation_check.py` | 4 | (updates the composition table) | Proliferation score; writer/eraser proteins |
| `analyze_cptac_robustness.py` | 12 | `cptac_histone_p53_robustness.csv` | 27-way robustness of histone index vs canonical score (slide 8) |
| `analyze_cptac_associations.py` | — | `cptac_acetylome_metabolome_associations*` | Full acetyl-site × metabolite screen (BH FDR) |
| `analyze_idh_tp53_checks.py` | — | `idh_mut_vs_wt_metabolites.csv` | 2-HG and metabolome by IDH; p53 score by TP53 |
| `analyze_idh_acetylome.py` | — | `idh_mut_vs_wt_acetyl_sites.csv` | IDH-mutant vs wild-type acetyl-sites |
| `analyze_idh_histone_all_tumors.py` | — | (prints) | Histone acetylation by IDH using all acetylome tumours |
| `analyze_hist_p53_within_idh.py` | — | (prints) | Histone index vs p53 output within IDH strata |
| `analyze_acetylcoa_machinery.py` | — | `acetylcoa_machinery_correlations.csv` | Acetyl-CoA supply enzymes, writers/erasers |
| `analyze_pantothenate_and_idh_audit.py` | — | (prints) | Pantothenate vs histone acetylation; IDH-mutant availability |

## TCGA (`scripts/tcga/`)
| Script | Step | Writes | Purpose |
|---|---|---|---|
| `analyze_selectivity_versions.py` | 9 | `selectivity_versions.csv`, `per_gene_prespecified.csv`, `tp53wt_scores_for_fig.csv` | Interaction under 4 gene-set versions; per-gene effects (slide 7) |
| `analyze_interaction_sensitivity.py` | 10 | (prints) | Gene set × adjustment × cohort (all TP53-wt vs LGG only) |
| `analyze_confounding_checks.py` | 11 | `tcga_confounding_checks.csv` | Oligodendroglioma surrogate; immune/EMT/inflammation/hypoxia adjustment (Milestone 2 preview) |
| `analyze_gsea_idh_tp53wt.py` | 14 (optional) | `genomewide_idh_effect_tp53wt.csv`, `gsea_hallmark_idh_tp53wt.csv` | Genome-wide adjusted IDH effect → preranked GSEA (Hallmark v7.0). Needs ~5 GB RAM |
| `analyze_idh_module_interaction.py` | — | (prints) | Earlier interaction analysis (superseded by step 9) |
| `analyze_tcga_interaction_shared_contract.py` | — | (prints) | Interaction with the Track B gene sets (superseded by Track B v1.1) |
| `analyze_tcga_subtype_methylation_rppa.py` | — | `tcga_p53_idh_methylation_table.csv` | Subtype surrogates, promoter methylation, RPPA |
| `analyze_methylation_within_idh.py` | — | `tcga_methylation_vs_expression_within_idh.csv` | Methylation dose vs expression within IDH-mutant |
| `analyze_tp53_expression_idh.py` | — | (prints) | TP53 mRNA/protein by IDH |

## Track B (`track_b/`)
| File | Step | Notes |
|---|---|---|
| `track_b_models.py` | 8b | v1.0, Asma's original (contract hash 957cbb7d6fed). Known issues: drops TIGAR (`C12orf5` case mismatch); stacked interaction model shares covariate slopes; no genes × samples detection for status tables |
| `track_b_models_v1_1.py` | 8 | v1.1 (hash 2e5334150c1b): fixes the above, hotspot IDH calls for MAF input, per-tumour contrast interaction with HC3 |

## Cell lines and other cohorts
| Script | Usage | Purpose |
|---|---|---|
| `scripts/ccle_prism/analyze_prism_hdaci.py` | `python3 scripts/ccle_prism/analyze_prism_hdaci.py data/raw/depmap data/raw/prism_19q4/secondary-screen-dose-response-curve-parameters.csv` | Milestone 3 preview: canonical score vs HDAC-inhibitor AUC |
| `scripts/ccle_prism/analyze_ccle_p53_split.py` | `python3 scripts/ccle_prism/analyze_ccle_p53_split.py data/raw/depmap` | CCLE p53 score by TP53; metabolite/histone links |
| `scripts/ccle_prism/analyze_ccle_metabolite_histone.py` | default | CCLE metabolites vs histone marks |
| `scripts/other_cohorts/analyze_idh_other_cancers.py` | default | IDH-mutant AML / cholangiocarcinoma |
| `scripts/other_cohorts/analyze_gse105447_idhi.py` | `python3 scripts/other_cohorts/analyze_gse105447_idhi.py data/raw/gse105447/GSE105447_Human.Genes.FPKM.UQNorm.Log2.xlsx data/raw/gse105447/GSE105447_series_matrix.txt.gz matrices` | IDH1-inhibitor xenografts |

## Figures (`scripts/figures/`)
| Script | Output (in `matrices/figures/`) | Used on |
|---|---|---|
| `make_midterm_final_figures.py` | `prelim_tcga.png`, `cptac_white.png`, `r1_both_arms_lower.png`, `r2_per_gene.png` | Slides 7, 8 |
| `make_midterm_figures.py` | `midterm_A_idh_canonical.png`, `midterm_B_histone_vs_canonical.png` | Source of slide 8 figure |
| `make_midterm_figure_feasibility.py` | `midterm_C_feasibility.png` | Backup |
| `make_midterm_figure_A2.py`, `make_midterm_figure_A3.py` | earlier versions of the main figure | Superseded |
| `make_mechanism_diagram.py`, `make_idh_reaction.py` | `python3 <script> <output.png>` | Earlier background diagrams |
| `make_figures.py`, `make_feature_catalog_and_plots.py` | `fig1–6_*.png`, `metabolite_feature_catalog.md`, `p53_proxy_scatterplots.png` | Week 5 exploration |
