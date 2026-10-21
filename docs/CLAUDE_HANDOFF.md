# Handoff: CPTAC GBM acetylome–metabolome analysis

This project is in `Mol-Omics-Project 3`. Continue the work from the existing local files; do not rebuild the matched cohort unless auditing it.

## User goal

Explore the CPTAC GBM matched acetylome and metabolome, inspect the 75-case matrix in a more usable visual interface, and identify promising acetylation–metabolite associations. The user has also asked about focusing on IDH1/IDH2 glioma cases.

## Main data and files

- Matched matrix: `week5/matrices/cptac_matched_sample_feature_matrix.csv.gz` — 75 cases × 15,161 features: 15,027 acetylation sites and 134 metabolites.
- Upload-friendly uncompressed matrix: `week5/matrices/cptac_matched_sample_feature_matrix.csv` (same table; about 11 MB).
- Interactive heatmap: `week5/matrices/cptac_matched_matrix_viewer.html` — feature search, assay filter, case search that narrows to one case column (clear to restore all cases), cell hover tooltip with exact source value, and clickable case IDs with details popup.
- Case mapping: `week5/matrices/cptac_aliquot_sample_map.csv`, `week5/matrices/cptac_matched_samples.csv`.
- Sample matching audit: `week5/matrices/cptac_sample_audit.md`.
- Raw acetylsite table: `week5/data/raw/cptac_gbm/CPTAC3_Glioblastoma_Multiforme_Acetylome.acetylsite.tmt11.tsv`.
- Raw metabolite matrix: `week5/data/raw/cptac_gbm/Metabolome/Metabolome/metabolome_pnnl.v4.0.tsv.gz`.
- CPTAC subtype annotations: `week5/data/raw/cptac_gbm/Clinical_Data_Subtypes/Clinical_Data_Subtypes/all_subtypes.v5.1.tsv`.
- Clinical annotations: `week5/data/raw/cptac_gbm/Clinical_Data_Subtypes/Clinical_Data_Subtypes/clinical_data_core.v5.1.tsv.gz`.
- CPTAC metadata notes: `week5/data/raw/cptac_gbm/GBM_Metadata_CancerCell2021/GBM_Metadata_CancerCell2021/README.md`.

## Cohort construction

Acetylome aliquot IDs were mapped to participant case IDs using the CPTAC discovery cohort aliquot map. The metabolomics matrix is keyed by case ID. The tumor-only exact intersection contains 75 cases. No fuzzy or inferred crosswalk was used. In the current tumor map, each case has one acetylome aliquot, so duplicate averaging did not produce these 75 rows.

There are 100 tumor-labeled map records including one withdrawn case; 99 non-withdrawn tumor cases are described in the study. The map has 10 normal comparators. The metabolomics source has 87 sample columns; 75 tumor case IDs overlap the mapped tumor cases. Unmatched IDs/exclusions are documented in the audit.

## Missingness and measurement interpretation

- Acetylome: 55.5% of site-by-case cells are missing. Median feature missingness is about 65%; 1,949 sites are complete across all 75. A practical ≥60/75 observation screen leaves 3,643 sites.
- Metabolome: 9.8% of cells are missing; 97/134 metabolites are complete and 118 have at least 60/75 observations.
- These blanks are already in the source tables; the case join did not create them. A blank is not proof of biological absence.
- Acetylome values are PDC TMT log ratios. Metabolite values are preserved in the PNNL source scale; do not compare raw magnitudes across assays.
- Site-level acetylation signal can reflect both acetylation and parent protein abundance. The current matched matrix has not been adjusted for total protein abundance.

## IDH status found so far

The subtype file has `IDH1_alter_status`; among the 75 matched cases, six are labeled `Missense`: `C3L-02041`, `C3L-02708`, `C3L-02900`, `C3L-02984`, `C3N-00663`, `C3N-03070`. The remaining 69 show `NA`; do not assume those are confirmed wild type without checking the annotation semantics or source mutation calls. This local annotation does not include an IDH2 status field. The `multiomic` field labels six cases `IDH mutant`.

The metabolite table contains `2-hydroxyglutaric acid`, but the local annotation is not enantiomer-specific. In the current exploratory screen, no acetylation-site association with this metabolite passed the global FDR cutoff.

## Association screen already run

Computed pairwise-complete Spearman rank correlations after screening to features measured in ≥60/75 cases, requiring ≥50 complete cases per pair. This gives 3,643 × 118 = 429,874 tested pairs. P-values use the standard t approximation for correlation significance, then Benjamini–Hochberg correction across the full tested family.

Files:

- `week5/matrices/cptac_acetylome_metabolome_association_screen.md` — summary and caveats.
- `week5/matrices/cptac_acetylome_metabolome_associations.csv.gz` — all screened pairs, ranked by absolute rho, with sample n, rho, approximate p, and global BH q.
- Upload-friendly ranked subset: `week5/matrices/cptac_associations_top_1000.csv`.
- `week5/matrices/cptac_association_top_pairs_adjusted.csv` — selected top pairs with raw rho and a sensitivity-check partial Spearman rho controlling for TMT plex and multiomic subtype. This is a selected subset, not a separately FDR-corrected adjusted screen.
- Reproducible first-pass screen: `week5/analyze_cptac_associations.py` (run from the project root with `python3 week5/analyze_cptac_associations.py`).

Main candidates:

1. **ME3 K181 – 3-phosphoglycerate:** rho +0.673, n=61, global BH q=3.67e-5. Sensitivity-check partial rho +0.678 after controlling for TMT plex and subtype. Leave-one-case-out rho ranged +0.659 to +0.712; excluding the six IDH-mutant subtype cases gave rho +0.711 (n=58). This is the strongest identified-metabolite candidate so far, but remains exploratory.
2. **CA1 K128 – Unknown 021:** rho +0.746, n=75, global BH q=6.47e-9. Several top Unknown 021 pairs are with HBA1/HBB/HBD acetylation features. The compound is unidentified locally; treat as an identification/quality lead, not a biological conclusion.
3. **IDH-related 2-hydroxyglutaric acid:** strongest pair was CLIP2 K859, rho −0.402, n=61, q=0.174; sensitivity-check adjusted rho −0.275. No site passed q<0.05 for this metabolite.

There were 573 total q<0.05 pairs including unknown metabolites; 298 of the q<0.05 pairs used named metabolites. Correlated/redundant acetylation features mean these are not necessarily independent signals.

## Suggested next analyses

1. Plot the case-level ME3 K181 vs 3-phosphoglycerate values, label IDH-mutant cases, and inspect for influential points and missingness.
2. Find matched total-proteome abundance for ME3, if available, and adjust the site signal before making claims about acetylation occupancy. If unavailable, describe the result as an association with the measured acetylation-site signal.
3. Investigate the identity/source annotation for Unknown 021 and whether hemoglobin-related features indicate tissue composition or another shared factor.
4. Before making a mutant-versus-wild-type comparison, resolve the 69 IDH1 `NA` cases and obtain IDH2 variant calls. Keep the small mutant group exploratory.

## Prompt to continue in Claude

“Please read `CLAUDE_HANDOFF.md` and inspect the referenced local files. Continue by making a case-level plot and sensitivity analysis for ME3 K181 vs 3-phosphoglycerate, showing the six IDH-mutant subtype cases distinctly and checking influential cases. Do not interpret site-level ratios as acetylation occupancy unless matched total-protein abundance is available. Report methods, sample count, and limitations.”
