#!/usr/bin/env bash
# Reproduce every Milestone 1 number and figure from data/raw/.
# Usage (from milestone1/):  bash run_milestone1.sh          (add RUN_GSEA=1 to also run the GSEA; needs ~5 GB RAM)
set -euo pipefail
cd "$(dirname "$0")"
step(){ echo; echo "=== $*"; }
step "1  Build matched CPTAC / Workbench matrices";            python3 scripts/build/build_week5_matrices.py
step "2  CPTAC p53 proxies, IDH/TP53 calls, histone index";    python3 scripts/cptac/analyze_p53_proxies.py
step "3  CPTAC tissue-composition scores";                     python3 scripts/cptac/analyze_composition_check.py
step "4  CPTAC proliferation score";                           python3 scripts/cptac/analyze_proliferation_check.py
step "5  p53 modules (CPTAC) + TCGA IDH/TP53 table";           python3 scripts/build/analyze_modules_tcga_ccle_glioma.py
step "6  TCGA clinical covariates";                            python3 scripts/build/analyze_tcga_adjusted.py
step "7  Track B inputs";                                      python3 scripts/build/prepare_trackb_inputs.py
step "8  Track B v1.1 (shared contract) - TCGA and CPTAC"
python3 track_b/track_b_models_v1_1.py replicate --expression track_b/inputs/tcga_rna.tsv --mutations track_b/inputs/tcga_mutsig.tsv \
        --clinical track_b/inputs/tcga_clinical_for_trackb.tsv --cohort-name TCGA_GBMLGG --outdir track_b/results_v1_1/replicate_tcga || true   # exit code encodes the gate verdict, not an error
python3 track_b/track_b_models_v1_1.py replicate --expression track_b/inputs/cptac_rna_lcids.tsv --mutations track_b/inputs/cptac_maf_lcids.maf \
        --clinical track_b/inputs/cptac_cli_lcids.tsv --cohort-name CPTAC_GBM --outdir track_b/results_v1_1/replicate_cptac || true
step "8b Track B v1.0 (original, for the audit trail)"
python3 track_b/track_b_models.py replicate --expression track_b/inputs/tcga_rna.tsv --mutations track_b/inputs/tcga_mutsig_samples_x_genes.tsv \
        --clinical track_b/inputs/tcga_clinical_for_trackb.tsv --cohort-name TCGA_GBMLGG --outdir track_b/results/v1_0_tcga || true
step "9  Selectivity under gene-set versions + per-gene";     python3 scripts/tcga/analyze_selectivity_versions.py
step "10 Sensitivity: gene set x adjustment x cohort";         python3 scripts/tcga/analyze_interaction_sensitivity.py
step "11 Confounding: WHO surrogate, immune/EMT/hypoxia";      python3 scripts/tcga/analyze_confounding_checks.py
step "12 CPTAC histone index vs p53: robustness";              python3 scripts/cptac/analyze_cptac_robustness.py
step "13 Figures"
python3 scripts/figures/make_midterm_figures.py
python3 scripts/figures/make_midterm_figure_feasibility.py
python3 scripts/figures/make_midterm_final_figures.py
if [ "${RUN_GSEA:-0}" = "1" ]; then step "14 GSEA (Milestone 2 preview)"; python3 scripts/tcga/analyze_gsea_idh_tp53wt.py; fi
echo; echo "Done. Key numbers: track_b/results_v1_1/replicate_tcga/trackB_replicate_log.txt, matrices/selectivity_versions.csv, matrices/cptac_histone_p53_robustness.csv"
