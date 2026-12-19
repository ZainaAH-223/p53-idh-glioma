# Final report analyses (analysis contract v2)

Everything in this folder reproduces the final CBIO7102 report. All gene lists and decision rules were locked in
`docs/ANALYSIS_CONTRACT_v2.md` and `gene_sets_v2.json` (hash **51d6d7c4d5b6**) before any cohort was analysed.
Every script prints the hash; if yours prints a different one, a locked file has been edited.

## Quick start
```bash
pip install -r requirements.txt     # Python 3.10, from the repository root
bash milestone2/run_final.sh        # runs Milestone 1 prerequisites, then all final analyses (~ a few minutes)
```
`track_b_models_v2.py replicate` exits with a non-zero code that encodes the gate verdict (PASS / FAIL / UNINTERPRETABLE); that is expected, not an error.

## Data (not redistributed)
| Cohort | Source | Where to put it |
|---|---|---|
| TCGA GBM/LGG (report's primary analysis) | UCSC Xena HiSeqV2 RSEM expression; cBioPortal `lgggbm_tcga_pub` mutation and clinical | Asma Khalil's scripts: `../tcga_primary/` |
| TCGA GBM/LGG (shared-pipeline check) | Broad Firehose, 28 Jan 2016 run (RNA-seq RSEM, MutSig2CV, clinical) | `milestone1/data/raw/tcga_gbmlgg/` |
| CPTAC GBM | PDC000245 / LinkedOmics (RNA-seq, acetylome, clinical, somatic MAF) | `milestone1/data/raw/cptac_gbm*/` |
| GLASS | Synapse, GLASS Consortium release (registration and data-use agreement required) | `milestone2/data/raw/glass/` |

Exact files, URLs and SHA-256 checksums for TCGA and CPTAC are in `milestone1/data/README.md` and `milestone1/data/MANIFEST.csv`.
For GLASS, place these files in `milestone2/data/raw/glass/`: `gene_tpm_matrix_all_samples.tsv`, `variants.passgeno.csv.gz`,
`variants.anno.csv.gz`, `clinical_cases.csv`, `clinical_surgeries.csv`, `biospecimen_samples.csv`, `biospecimen_aliquots.csv`,
`analysis_rna_blocklist.csv`. GLASS terms do not allow redistribution, so neither the raw files nor any per-patient table derived
from them is committed here.

## Scripts
| Script | What it does | Output |
|---|---|---|
| `../milestone1/track_b/track_b_models_v2.py` | Locked pipeline: builds arm scores, fits OLS (HC3) in TP53-wild-type tumours, applies gate criteria P1.1 to P1.4 | `results/tcga_v2/`, `results/cptac_v2/` |
| `scripts/tcga_confounding_v2.py` | TCGA sensitivity checks: oligodendroglioma-like surrogate, immune/EMT/inflammation/hypoxia covariates | `results/tcga_v2_confounding_checks.csv` |
| `scripts/cptac_mediation_v2.py` | CPTAC path model (Baron & Kenny), bootstrap CI for a x b (5,000 resamples, seed 7), tissue-composition sensitivity | `results/cptac_v2_mediation.csv` |
| `scripts/glass_replication.py` | GLASS replication: excludes TCGA overlaps and QC-blocklisted samples, primary tumours only, IDH/TP53 from variant calls | `results/glass_v2_models.csv` |
| `scripts/figures/` | Report figures 1 to 3 | `figures/report/` |

## Where each number in the report comes from
| Report section | Number | File |
|---|---|---|
| 3.1 / Discussion | TCGA primary (Asma Khalil): 370 TP53-WT, 192 IDH-mutant, 343 in adjusted model; canonical -0.34, metabolic -0.03, contrast -0.31 (p < 0.001); gate PASS | `../tcga_primary/results/tcga_v2/tcga_v2_results.csv` (script: `../tcga_primary/analysis_v2/run_tcga_v2.py`) |
| 3.1 / Discussion | Contrast after immune/EMT/inflammation/hypoxia adjustment: +0.01, p = 0.94 (shared pipeline, n = 359) | `results/tcga_v2_confounding_checks.csv` |
| Check | Shared-pipeline TCGA run (Firehose, n = 359, 183 IDH-mutant): canonical -0.38, contrast -0.29; gate PASS | `results/tcga_v2/part1_models.csv`, `part1_gate.json` |
| 3.2 | CPTAC paths a, b, c, c' and indirect a x b = -0.33 [-0.81, -0.02] | `results/cptac_v2_mediation.csv` (row 1) |
| 3.2 | Indirect effect with tissue composition: -0.09 [-0.41, 0.11] | `results/cptac_v2_mediation.csv` (row 4) |
| 3.2 | CPTAC module-score gate: 3 IDH-mutant (1 TP53-WT), UNINTERPRETABLE | `results/cptac_v2/part1_gate.json`, `results/cptac_v2.log` |
| 3.3 | GLASS TP53-WT model: canonical -0.17, contrast -0.59 (p = 0.055) | `results/glass_v2_models.csv` |
| 3.3 | GLASS TP53-as-covariate model: canonical -0.51, contrast -0.42 (p = 0.003) | `results/glass_v2_models.csv` |
