# Week 5 dataset acquisition and organization

## What is ready

This folder contains the public processed data acquired for the project, a reproducible matrix builder, a cohort-scoped sample index, and a source inventory. The main matched CPTAC matrix has one row per case and assay-specific columns: `acetyl:<gene>:<site>` for TMT acetylsite log ratios and `metabolite:<name>` for PNNL metabolite values. Source values retain their original scales; do not compare magnitudes across the acetylome and metabolome without appropriate modeling.

The CPTAC matrix joins by case ID through the study's aliquot mapping workbook. The aliquot map contains 100 tumor-labeled records, including one explicitly withdrawn record, plus 10 normal comparators; this reconciles to 99 non-withdrawn tumor cases plus 10 normals in the study description. The metabolome matrix has 87 sample columns; 75 tumor cases overlap with the acetylome and are included in the matched matrix. The unmatched IDs and exclusions are documented in `matrices/cptac_sample_audit.md`.

The Metabolomics Workbench studies are each represented by a sample-by-feature matrix and a sample factor table. Ivy GAP is provided in its original gene-by-RNA-well FPKM matrix orientation, with separate sample and gene lookup tables. The MSKCC archive contains clinical, mutation, CNA, and SV data; it has no RNA-seq in the current cBioPortal study metadata. GLASS and Visium remain source-indexed but are not fully downloaded; see `matrices/follow_up_access.md`.

## Build or rebuild the processed matrices

Run from this directory with the bundled Python environment and pandas/openpyxl available:

```bash
python build_week5_matrices.py
```

The builder writes the CPTAC matched matrix, Workbench matrices/factors, `cohort_sample_index.csv`, and `build_summary.txt` under `matrices/`.

## Folder map

- `data/raw/`: acquired source files grouped by study/accession.
- `matrices/`: derived analysis matrices, sample index, mapping, and access notes.
- `build_week5_matrices.py`: reproducible transformation script.
- `dataset_inventory.csv`: one row per source/accession, with sample counts, paths, join keys, and caveats.

The sample index scopes every sample ID by `study_id`. Do not join patients across studies by matching strings unless the source explicitly provides a cross-study linkage.

## Additional cell-line and chromatin resources

The inventory now includes CCLE molecular profiles, DepMap functional screens, CCLE Global Chromatin Profiling (bulk histone H3 modifications measured by MRM), and glioblastoma locus-specific chromatin profiling (GSE217349). CCLE and DepMap model sets overlap substantially, so map cell lines to a single model table rather than treating them as independent patient cohorts. The global histone assay and ChIP-seq/ATAC-seq datasets measure different layers and should remain separately labeled. These additional source files have not yet been downloaded.
