#!/usr/bin/env bash
# Reproduce every number in the final report (analysis contract v2, gene-set hash 51d6d7c4d5b6).
# Run from the repository root:  bash milestone2/run_final.sh
# Prerequisites: raw data downloaded as described in milestone2/README.md, and pip install -r requirements.txt
set -e
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
export GENE_SETS_JSON="$ROOT/milestone2/gene_sets_v2.json"

echo "== 1/5  Milestone 1 pipeline (builds the matrices and Track B inputs the final analysis reads)"
cd "$ROOT/milestone1"
bash run_milestone1.sh

echo "== 2/5  Locked gate, TCGA (Part 1)"
python3 track_b/track_b_models_v2.py replicate \
    --expression track_b/inputs/tcga_rna.tsv --mutations track_b/inputs/tcga_mutsig.tsv \
    --clinical track_b/inputs/tcga_clinical_for_trackb.tsv \
    --cohort-name TCGA_GBMLGG --outdir "$ROOT/milestone2/results/tcga_v2" || true   # exit code encodes the gate verdict

echo "== 3/5  Locked gate, CPTAC (Part 1)"
python3 track_b/track_b_models_v2.py replicate \
    --expression track_b/inputs/cptac_rna_lcids.tsv --mutations track_b/inputs/cptac_maf_lcids.maf \
    --clinical track_b/inputs/cptac_cli_lcids.tsv \
    --cohort-name CPTAC_GBM --outdir "$ROOT/milestone2/results/cptac_v2" || true

echo "== 4/5  TCGA confounding checks (oligo-like surrogate; immune/EMT/inflammation/hypoxia)"
python3 "$ROOT/milestone2/scripts/tcga_confounding_v2.py"

echo "== 5/5  CPTAC mediation and GLASS replication"
cd "$ROOT/milestone2"
python3 scripts/cptac_mediation_v2.py
python3 scripts/glass_replication.py

echo "Done. Results in milestone2/results/ (see milestone2/README.md for which file holds which number)."
