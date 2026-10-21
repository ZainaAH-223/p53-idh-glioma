"""Derive the Track B input files from data/raw (all derived files are git-ignored and can be rebuilt).
TCGA:  tcga_rna.tsv, tcga_mutsig.tsv (genes x samples), tcga_mutsig_samples_x_genes.tsv (for v1.0), tcga_clinical_for_trackb.tsv
CPTAC: *_lcids files = same data with lower-case case IDs (v1.0's orientation heuristic mistook upper-case IDs for genes).
Run from milestone1/: python3 scripts/build/prepare_trackb_inputs.py"""
import gzip, shutil, pandas as pd, os, sys
R="data/raw/"; O=(sys.argv[1].rstrip("/")+"/") if len(sys.argv)>1 else "track_b/inputs/"; os.makedirs(O,exist_ok=True)
def gunzip(src,dst):
    with gzip.open(src,"rb") as a, open(dst,"wb") as b: shutil.copyfileobj(a,b)
T=R+"tcga_gbmlgg/Human__TCGA_GBMLGG__"
gunzip(T+"UNC__RNAseq__HiSeq_RNA__01_28_2016__BI__Gene__Firehose_RSEM_log2.cct.gz",O+"tcga_rna.tsv")
gunzip(T+"WUSM__Mutation__GAIIx__01_28_2016__BI__Gene__Firehose_MutSig2CV.cbt.gz",O+"tcga_mutsig.tsv")
m=pd.read_csv(O+"tcga_mutsig.tsv",sep="\t",index_col=0)
m.T.reset_index().rename(columns={"index":"sample"}).to_csv(O+"tcga_mutsig_samples_x_genes.tsv",sep="\t",index=False)
c=pd.read_csv(T+"MS__Clinical__Clinical__01_28_2016__BI__Clinical__Firehose.tsi",sep="\t",index_col=0).T
pd.DataFrame({"sample":c.index,"age":pd.to_numeric(c.years_to_birth,errors="coerce"),"sex":c.gender.values,
              "grade":[4 if "gbm" in str(h) else 2 for h in c.histological_type]}).to_csv(O+"tcga_clinical_for_trackb.tsv",sep="\t",index=False)
# NOTE: 'grade' is a cohort indicator (GBM = 4, LGG = 2), not WHO grade.
L=lambda s: s.str.lower()
rna=pd.read_csv(R+"cptac_gbm_extra/HS_CPTAC_GBM_rnaseq_fpkm_uq_log2.cct",sep="\t"); rna.columns=[rna.columns[0]]+[x.lower() for x in rna.columns[1:]]; rna.to_csv(O+"cptac_rna_lcids.tsv",sep="\t",index=False)
ac=pd.read_csv(R+"cptac_gbm_linkedomics/HS_CPTAC_GBM_acetylome_mssm_site.cct",sep="\t"); ac.columns=[ac.columns[0]]+[x.lower() for x in ac.columns[1:]]; ac.to_csv(O+"cptac_acetylome_lcids.tsv",sep="\t",index=False)
cli=pd.read_csv(R+"cptac_gbm_linkedomics/HS_CPTAC_GBM_CLI.tsi",sep="\t"); cli.iloc[:,0]=cli.iloc[:,0].astype(str).str.lower(); cli.to_csv(O+"cptac_cli_lcids.tsv",sep="\t",index=False)
maf=pd.read_csv(R+"cptac_gbm_extra/somaticwrapper_all_cases_filtered.v4.0.20200430.maf.gz",sep="\t",comment="#",low_memory=False)
maf["Tumor_Sample_Barcode"]=maf.Tumor_Sample_Barcode.str.replace(r"_T$","",regex=True).str.lower(); maf.to_csv(O+"cptac_maf_lcids.maf",sep="\t",index=False)
print("Track B inputs written to",O)
