# Week 5 follow-up data access

## GLASS

The GLASS project is public to browse, but Synapse requires an authenticated account to download files. Use the Synapse project `syn17038081` and select the public processed tables for clinical annotation, variants/CNA, and available gene or transcript expression. The current GLASS resource is heterogeneous and expression is available only for a subset of cases. Raw sequencing files are governed separately and are not required for this roadmap analysis.

## Visium

The roadmap describes about 50 GBM sections but does not give an accession. The likely Ravi et al. source found from the reference is Dryad DOI `10.5061/dryad.h70rxwdmj`; it contains multi-gigabyte archives and the paper describes 28 specimens from 20 patients. Only its metadata is staged locally. Please confirm whether this is the intended Visium cohort and which subset/files are required before downloading the large archive.

## Roadmap source correction

The current public cBioPortal `glioma_mskcc_2019` study contains clinical and genomic data but reports zero RNA-seq samples. Use MSKCC for mutation/genotype models; use CPTAC RNA-seq and GLASS expression (where available) for RNA-based cofactor scoring, or identify a separate MSKCC RNA-seq cohort if one was intended.
