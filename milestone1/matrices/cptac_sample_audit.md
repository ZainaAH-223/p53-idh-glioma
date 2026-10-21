# CPTAC sample audit

## Reconciled counts

- Aliquot map rows with PDC CPTAC aliquot IDs: **110** total: **100 tumor-labeled** and **10 normal**.
- Of the 100 tumor-labeled records, **one is explicitly marked withdrawn** (`Withdrawn C3L-03747`); this leaves **99 non-withdrawn tumor cases**, consistent with the study description of 99 GBM cases. The 10 mapped normals are GTEx-labeled comparators.
- Metabolomics matrix: **87 sample columns** (excluding the metabolite-name column).
- Tumor IDs present in both the tumor-labeled aliquot map and metabolomics matrix: **75**.
- Mapped tumor-labeled IDs without a matching metabolomics column: **25** (including the withdrawn record).
- Metabolomics identifiers absent from the tumor-labeled participant-ID set: **12**. Their sample class/crosswalk is unresolved in the downloaded map and they were not force-matched.
- Matched feature matrix: **75 unique tumor cases**, **15,027 acetylsite features** and **134 metabolite features**; case IDs are unique and exactly match `cptac_matched_samples.csv`.

## Analysis set and exclusions

The current matrix is a tumor-only intersection. It excludes normal comparators, tumor-labeled map records without a metabolomics column, metabolomics identifiers that do not map to a tumor case in the downloaded aliquot map, and the explicitly withdrawn case. No crosswalk was inferred for unmatched identifiers.

## Limitation to resolve before final modeling

The aliquot map has 99 non-withdrawn tumor-labeled cases, but the assay intersection available in the current files is 75. This audit reconciles the 99-versus-100 tumor map count; it does not explain all assay-level missingness or verify that the 87 metabolomics columns represent only tumor samples. Keep the 75-case analysis set unless additional source files and explicit sample crosswalks support a justified change.

## Source files

- `cptac_aliquot_sample_map.csv`
- `cptac_matched_samples.csv`
- `cptac_matched_sample_feature_matrix.csv.gz`
- `../data/raw/cptac_gbm/Metabolome/Metabolome/metabolome_pnnl.v4.0.tsv.gz`
- `../data/raw/cptac_gbm/CPTAC3_Glioblastoma_Multiforme_Acetylome.acetylsite.tmt11.tsv`
