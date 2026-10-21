# Data sources

All data are public, processed (level 3–4) files. They are **not** stored in git (`milestone1/data/raw/` is git-ignored). To reproduce, download each file into the folder shown, then check it against `MANIFEST.csv` (SHA-256). "Downloaded" is the local file date. File names are kept exactly as provided by the source.

| Folder (`data/raw/…`) | Dataset | Persistent identifier / source | Files used | Downloaded | Used for |
|---|---|---|---|---|---|
| `tcga_gbmlgg/` | TCGA GBM + LGG (merged GBMLGG), Broad Firehose run 2016-01-28, via LinkedOmics | https://www.linkedomics.org/data_download/TCGA-GBMLGG/ | RNA-seq RSEM log2 (UNC HiSeq), MutSig2CV gene-level mutations, clinical (`.tsi`), 450k methylation (gene), RPPA, GISTIC2 focal CNV | 2026-10-15 | Main IDH analysis (Milestone 1) |
| `tcga_laml_chol/` | TCGA LAML and CHOL, Firehose 2016-01-28, via LinkedOmics | https://www.linkedomics.org/data_download/TCGA-LAML/ · …/TCGA-CHOL/ | RSEM log2, MutSig2CV | 2026-10-17 | IDH outside glioma (side check) |
| `cptac_gbm/` | CPTAC GBM Discovery cohort (Wang et al., *Cancer Cell* 2021) | PDC000245 (acetylome), PDC000204 (proteome), PDC metabolome; https://pdc.cancer.gov/pdc/study/PDC000245 | TMT11 acetylsite/acetylpeptide, TMT11 proteome, PNNL metabolome v4.0, `Clinical_Data_Subtypes` v5.1, `GBM_Metadata_CancerCell2021` (aliquot ↔ case maps, protocols) | 2026-09-28 (proteome 2026-10-05) | Acetylome, metabolome, proteome; histone index |
| `cptac_gbm_extra/` | CPTAC GBM RNA, WGS CNV, somatic MAF (somaticwrapper v4.0, 2020-04-30), via LinkedOmics | https://www.linkedomics.org/data_download/CPTAC-GBM/ | `HS_CPTAC_GBM_rnaseq_fpkm_uq_log2.cct`, `…wgs_somatic_cnv_per_gene.cct`, `somaticwrapper_all_cases_filtered.v4.0.20200430.maf.gz` | 2026-10-15 | p53 scores, IDH/TP53 calls |
| `cptac_gbm_linkedomics/` | CPTAC GBM clinical + MSSM acetylome (site level), via LinkedOmics | https://www.linkedomics.org/data_download/CPTAC-GBM/ | `HS_CPTAC_GBM_CLI.tsi`, `HS_CPTAC_GBM_acetylome_mssm_site.cct` | 2026-10-18 | TP53 acetyl-site check; Track B |
| `cptac_other_cancers/` | CPTAC LUAD acetylome + RNA, via LinkedOmics | https://www.linkedomics.org/data_download/CPTAC-LUAD/ | acetylproteome ratio, RNA | 2026-10-15 | TP53 acetyl-site check |
| `ccle/` | CCLE metabolomics (2019-05-02) and Global Chromatin Profiling (2018-11-30) | DepMap portal, CCLE 2019 release; Li et al. *Nat Med* 2019; Ghandi et al. *Nature* 2019 | `CCLE_metabolomics_20190502.csv`, `CCLE_GlobalChromatinProfiling_20181130.csv`, `Model.csv` | 2026-10-15 | Cell-line checks |
| `depmap/` | DepMap Public: model annotation, expression (TPM log+1), somatic mutations | https://depmap.org/portal/data_page/ — **release name to be recorded** (files downloaded 2026-10-15) | `Model.csv`, `OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv`, `OmicsSomaticMutations.csv` | 2026-10-15 (copied into project 2026-10-21) | Milestone 3: PRISM test |
| `prism_19q4/` | PRISM Repurposing 19Q4, secondary screen (Corsello et al., *Nat Cancer* 2020) | https://depmap.org/repurposing/ | `secondary-screen-dose-response-curve-parameters.csv`, `secondary-screen-cell-line-info.csv` | 2026-10-18 | Milestone 3: HDAC inhibitors |
| `gse105447/` | IDH1-inhibitor (MRK-A) glioma xenografts | GEO GSE105447 | FPKM-UQ log2 xlsx, series matrix | 2026-10-18 | Stretch: perturbation |
| `ivygap_GSE107559/` | Ivy Glioblastoma Atlas (anatomic regions) | GEO GSE107559 | FPKM table, sample/gene keys | 2026-09-28 | Stretch: spatial |
| `metabolomics_ST005093/`, `lipidomics_ST005089/` | Metabolomics Workbench glioma studies | ST005093, ST005089 | `data.tsv`, `factors.tsv`, `mwtab.txt` | 2026-09-28 | Early exploration |
| `mskcc_glioma_2019/` | MSKCC glioma 2019 (cBioPortal) | cBioPortal `glioma_mskcc_2019` | clinical, mutations, CNA, SV (no RNA) | 2026-09-28 | Not used in Milestone 1 |
| `visium_ravi_2022/` | Ravi et al. 2022 Visium (metadata only) | Dryad (see `dryad_dataset_metadata.json`) | metadata only | 2026-09-28 | Stretch: spatial (not downloaded) |
| `glass/` | GLASS longitudinal glioma | Synapse (registration required) | — (access pending) | — | Milestone 3 |

The full source inventory (including identified-but-not-downloaded datasets, sample counts and join keys) is in `dataset_inventory.csv`.

## Access terms
All files are open-access processed data. TCGA and CPTAC data follow the NCI GDC/PDC data-use policies (cite the original publications; no attempt to re-identify participants). DepMap/CCLE/PRISM data are released under CC BY 4.0. GEO and Metabolomics Workbench data follow the submitters' terms. Cite the original sources when reusing.

## Sample-ID conventions
- CPTAC: case `C3L-00104`; MAF `C3L-00104_T` (suffix stripped); PDC columns are aliquots (`CPT0204410003 Log Ratio`) mapped through `matrices/cptac_aliquot_sample_map.csv`; 10 GTEx normal-brain samples are excluded.
- TCGA (LinkedOmics): `TCGA.06.0125` (dots, patient level). Sample type is primary tumour.
- DepMap: `ACH-xxxxxx` ModelID.
- No cross-study patient matching is ever performed.

## Known caveats
- TCGA `grade` in the Track B inputs is a cohort indicator (GBM = 4, LGG = 2), not WHO grade; arm-level 1p/19q is not in these files.
- IDH hotspot filtering (R132/R140/R172) is applied only where protein changes are available (CPTAC MAF); TCGA MutSig calls are gene-level.
- CPTAC has 6 IDH-mutant tumours by the CPTAC multi-omic subtype label (all 2-HG-high); the MAF hotspot call alone finds 3 (Track B uses the MAF call).
