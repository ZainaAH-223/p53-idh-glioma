"""GSE105447: IDH1-mutant glioma xenografts (BT142 responsive, GB10 non-responsive) treated with IDH1 inhibitor MRK-A vs vehicle.
Do canonical p53 targets rise with IDH1 inhibition? Usage: python3 analyze_gse105447_idhi.py <expression.xlsx> <series_matrix.txt.gz> <outdir>"""
import sys, gzip, os, numpy as np, pandas as pd
from scipy import stats
xlsx,smx,out=sys.argv[1:4];os.makedirs(out,exist_ok=True)
CANON=["CDKN1A","MDM2","BAX","BBC3","PMAIP1","GADD45A"]
METAB=["TIGAR","SCO2","GLS2","SESN1","SESN2","RRM2B","FDXR","TP53I3","PANK1","LPIN1","ALDH4A1"]
E=pd.read_excel(xlsx).set_index("GENE ID");E=E[~E.index.duplicated()]
meta={}
for line in gzip.open(smx,"rt"):
    if line.startswith("!Sample_title"):titles=[x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
    if line.startswith("!Sample_characteristics_ch1"):
        v=[x.strip('"') for x in line.rstrip("\n").split("\t")[1:]];k=v[0].split(":")[0]
        meta[k]=[x.split(": ",1)[1] for x in v]
S=pd.DataFrame(meta,index=titles);S["treated"]=S.treatment.str.contains("MRK-A")
print(pd.crosstab(S.model,S.treated))
rows=[];gene_rows=[]
for model in ["BT142","GB10"]:
    s=S[S.model==model];X=E[s.index]
    for name,genes in [("canonical",CANON),("metabolic",METAB)]:
        g=[x for x in genes if x in X.index];Z=X.loc[g];Z=Z.sub(Z.mean(1),axis=0).div(Z.std(1).replace(0,np.nan),axis=0);sc=Z.mean()
        a,b=sc[s.treated],sc[~s.treated];t,p=stats.ttest_ind(a,b,equal_var=False);u=stats.mannwhitneyu(a,b)[1]
        rows.append((model,name,len(g),int(len(a)),int(len(b)),a.mean()-b.mean(),t,p,u))
    for g in CANON+METAB+["TP53","SLC7A11"]:
        if g not in X.index: continue
        v=X.loc[g];a,b=v[s.treated],v[~s.treated];t,p=stats.ttest_ind(a,b,equal_var=False)
        gene_rows.append((model,g,"canonical" if g in CANON else "metabolic" if g in METAB else "other",b.mean(),a.mean()-b.mean(),p))
R=pd.DataFrame(rows,columns=["model","module","genes","n_treated","n_vehicle","diff_treated_minus_vehicle_z","welch_t","welch_p","mwu_p"])
G=pd.DataFrame(gene_rows,columns=["model","gene","module","vehicle_mean_log2","log2FC_treated_vs_vehicle","welch_p"])
print("\nModule scores (z within model; treated minus vehicle):");print(R.round(3).to_string(index=False))
print("\nPer gene (log2 FC, treated vs vehicle):");print(G.pivot(index=["module","gene"],columns="model",values="log2FC_treated_vs_vehicle").round(2).join(G.pivot(index=["module","gene"],columns="model",values="welch_p").round(3),rsuffix="_p").to_string())
R.to_csv(f"{out}/gse105447_module_scores.csv",index=False);G.to_csv(f"{out}/gse105447_per_gene.csv",index=False)
