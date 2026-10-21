"""Selectivity under four gene-set versions + per-gene IDH effects (TCGA, TP53-wild-type).
Model: OLS + HC3, covariates IDH + gbm + age + male + proliferation + neuronal (same as Track B v1.1).
Writes matrices/selectivity_versions.csv, matrices/per_gene_prespecified.csv, matrices/tp53wt_scores_for_fig.csv.
Versions 2-4 are post hoc / exploratory. Run from milestone1/."""
import glob, pandas as pd, statsmodels.formula.api as smf
R=pd.read_csv(glob.glob("data/raw/tcga_gbmlgg/*RSEM_log2*")[0],sep="\t",index_col=0)
D=pd.read_csv("matrices/tcga_p53_idh_table_with_clinical.csv",index_col=0);ids=[i for i in D.index if i in R.columns];D=D.loc[ids]
def z(g): v=R.loc[g,ids].astype(float);return (v-v.mean())/v.std()
def sc(genes,flip=()): return pd.concat([(-z(g) if g in flip else z(g)) for g in genes if g in R.index],axis=1).mean(axis=1)
CAN=["CDKN1A","MDM2","BAX","BBC3","PMAIP1","GADD45A"];M5=["SLC7A11","C12orf5","GLS2","SESN1","SESN2"]
M11=["C12orf5","SCO2","GLS2","SESN1","SESN2","RRM2B","FDXR","TP53I3","PANK1","LPIN1","ALDH4A1"]
D["pro"]=sc(["MKI67","PCNA","TOP2A","MCM2","MCM3","MCM7","RRM2","TYMS","CCNB1"]);D["neu"]=sc(["SNAP25","SYT1","NEFL","NEFM","SYN1","GAD1","SLC17A7"]);D["IDH"]=D.idh.astype(int)
wt=D[~D.tp53].dropna(subset=["age","male"]).copy(); F="IDH + gbm + age + male + pro + neu"; rows=[]
def run(lab,can,met):
    w=wt.assign(c=can.reindex(wt.index),m=met.reindex(wt.index));w["con"]=w.c-w.m;r={"version":lab}
    for y in ["c","m","con"]:
        f=smf.ols(f"{y} ~ {F}",data=w).fit(cov_type="HC3");ci=f.conf_int().loc["IDH"]
        r.update({y+"_b":f.params.IDH,y+"_lo":ci[0],y+"_hi":ci[1],y+"_p":f.pvalues.IDH})
    rows.append(r)
run("Pre-specified (5 metabolic genes)",sc(CAN),sc(M5))
run("Pre-specified, SLC7A11 sign corrected",sc(CAN),sc(M5,flip=["SLC7A11"]))
run("Broad metabolic set (11 genes)",sc(CAN),sc(M11))
run("3KR-validated genes only*",sc(["CDKN1A","BBC3","PMAIP1"]),sc(["C12orf5","GLS2","SLC7A11"],flip=["SLC7A11"]))
V=pd.DataFrame(rows);V.to_csv("matrices/selectivity_versions.csv",index=False);print(V.round(3).to_string())
g=[]
for gene in CAN+M5:
    f=smf.ols(f"y ~ {F}",data=wt.assign(y=z(gene).reindex(wt.index))).fit(cov_type="HC3");ci=f.conf_int().loc["IDH"]
    g.append((gene,"canonical" if gene in CAN else "metabolic",f.params.IDH,ci[0],ci[1],f.pvalues.IDH))
G=pd.DataFrame(g,columns=["gene","arm","b","lo","hi","p"]);G.to_csv("matrices/per_gene_prespecified.csv",index=False);print(G.round(3).to_string())
wt[["IDH","pro","neu"]].assign(canonical=sc(CAN).reindex(wt.index),metabolic=sc(M5).reindex(wt.index),metabolic_slc_corr=sc(M5,flip=["SLC7A11"]).reindex(wt.index)).to_csv("matrices/tp53wt_scores_for_fig.csv")
