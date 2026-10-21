"""TCGA interaction re-run with the SHARED CONTRACT modules from track_b_models.py (Asma's):
metabolic = SLC7A11, TIGAR/C12orf5, GLS2, SESN1, SESN2; + neuronal-content covariate; HC3 / clustered SE. Run from milestone1/."""
import glob, numpy as np, pandas as pd, statsmodels.formula.api as smf
from scipy import stats
CAN=["CDKN1A","MDM2","BAX","BBC3","PMAIP1","GADD45A"];MET=["SLC7A11","TIGAR","C12orf5","GLS2","SESN1","SESN2"]
PROL=["MKI67","PCNA","TOP2A","MCM2","MCM3","MCM7","RRM2","TYMS","CCNB1"];NEU=["SNAP25","SYT1","RBFOX3","NEFL","NEFM","SYN1","GAD1","SLC17A7"]
R=pd.read_csv(glob.glob("data/raw/tcga_gbmlgg/*RSEM_log2*")[0],sep="\t",index_col=0)
D=pd.read_csv("matrices/tcga_p53_idh_table_with_clinical.csv",index_col=0);ids=[i for i in D.index if i in R.columns];D=D.loc[ids]
def sc(g):
    g=[x for x in g if x in R.index];Z=R.loc[g,ids].astype(float);Z=Z.sub(Z.mean(1),axis=0).div(Z.std(1),axis=0);return Z.mean(),g
for k,g in [("canonical",CAN),("metabolic",MET),("prolif_c",PROL),("neuronal",NEU)]:
    D[k],used=sc(g);print(k,"genes used:",used)
D["IDH_mut"]=D.idh.astype(int)
for lab,d,cov in [("TP53-wt",D[~D.tp53],"gbm + age + male + prolif_c + neuronal"),("TP53-wt LGG",D[(~D.tp53)&(D.gbm==0)],"age + male + prolif_c + neuronal")]:
    d=d.dropna(subset=["canonical","metabolic","age","male"])
    for m in ["canonical","metabolic"]:
        f=smf.ols(f"{m} ~ IDH_mut + {cov}",data=d).fit(cov_type="HC3");print(f"{lab:12s} {m:9s} IDH {f.params.IDH_mut:+.3f} p={f.pvalues.IDH_mut:.2g} n={len(d)}")
    L=pd.concat([d[[m,"IDH_mut","gbm","age","male","prolif_c","neuronal"]].rename(columns={m:"score"}).assign(module=m,sample=d.index) for m in ["canonical","metabolic"]])
    fi=smf.ols(f"score ~ IDH_mut*C(module, Treatment('metabolic')) + {cov}",data=L).fit(cov_type="cluster",cov_kwds={"groups":L["sample"]})
    k=[x for x in fi.params.index if "IDH_mut:" in x][0];print(f"{lab:12s} INTERACTION {fi.params[k]:+.3f} SE {fi.bse[k]:.3f} p={fi.pvalues[k]:.2g}  (IDH-mut {int(d.IDH_mut.sum())}, wt {int((1-d.IDH_mut).sum())})")
    a,b=d.metabolic[d.IDH_mut==1],d.metabolic[d.IDH_mut==0];print(f"   raw metabolic diff {a.median()-b.median():+.2f} MWU p={stats.mannwhitneyu(a,b)[1]:.2g}")
