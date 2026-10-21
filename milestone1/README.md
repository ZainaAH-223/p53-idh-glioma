# milestone1 — Milestone 1 data, code and results

Run every script **from this folder** (`milestone1/`): all paths are relative to it.

## Layout
| Folder | Contents |
|---|---|
| `data/raw/` | Source files exactly as downloaded (git-ignored). Sources, identifiers and access terms: [`data/README.md`](data/README.md); checksums: `data/MANIFEST.csv`; inventory: `data/dataset_inventory.csv` |
| `matrices/` | Derived tables and results (CSV) + `figures/`. Column definitions: [`matrices/DATA_DICTIONARY.md`](matrices/DATA_DICTIONARY.md) |
| `scripts/build/` | Build the analysis tables from `data/raw/` |
| `scripts/cptac/` | CPTAC GBM analyses (acetylome, metabolome, proteome, histone index vs p53 output) |
| `scripts/tcga/` | TCGA GBM/LGG analyses (IDH effect, selectivity, sensitivity, confounding, GSEA) |
| `scripts/ccle_prism/` | CCLE / DepMap / PRISM cell-line analyses (Milestone 3 preview) |
| `scripts/other_cohorts/` | IDH-mutant AML/cholangiocarcinoma; GSE105447 IDH1-inhibitor xenografts |
| `scripts/figures/` | All figure scripts |
| `track_b/` | Shared analysis contract: `track_b_models.py` (v1.0, Asma, unchanged) and `track_b_models_v1_1.py` (fixed); `inputs/` is rebuilt by `scripts/build/prepare_trackb_inputs.py` |
| `resources/` | MSigDB Hallmark v7.0 gene sets used by the GSEA |
| `presentation/` | Midterm deck (`old/` = superseded versions) |
| `docs/` | Older week-5 notes |

## How to reproduce
```bash
python3 scripts/build/verify_manifest.py raw   # check downloaded data
bash run_milestone1.sh                         # ~1 min; RUN_GSEA=1 adds the GSEA (~5 GB RAM)
python3 scripts/build/verify_manifest.py       # outputs should match the recorded checksums
```
Order and what each step produces: [`SCRIPTS.md`](SCRIPTS.md). Where every reported number comes from: [`RESULTS.md`](RESULTS.md).

## Conventions
- **Sample IDs.** CPTAC case IDs `C3L-xxxxx`/`C3N-xxxxx`; the MAF appends `_T` (stripped); PDC proteome/acetylome columns are aliquot IDs `CPTxxxxxxxxxx`, mapped to cases with `matrices/cptac_aliquot_sample_map.csv`. TCGA barcodes are cut to the 12-character patient ID and use dots in LinkedOmics files (`TCGA.06.0125`). IDs are never matched across studies.
- **Gene symbols** are HGNC; TIGAR appears under its old symbol `C12orf5` in TCGA.
- **Scores** are mean z-scores computed within each cohort, so values are relative to that cohort and are not compared across cohorts.
- **Random seeds:** bootstrap/permutation seed 7 (`analyze_cptac_robustness.py`), GSEA seed 7 with 5,000 permutations, figure jitter seed 1.
- **Pre-specified vs post hoc.** The canonical (6) and metabolic (5) gene sets in `track_b/` were fixed before the TCGA run. The SLC7A11 sign flip, the broad 11-gene set and the 3KR-only set are post hoc/exploratory and are labelled as such.
