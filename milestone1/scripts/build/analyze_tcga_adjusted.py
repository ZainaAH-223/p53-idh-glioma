"""TCGA GBMLGG: IDH effect on p53 score adjusted for histology (GBM vs LGG), age, sex, proliferation. Run from milestone1/."""
import glob, numpy as np, pandas as pd, numpy.linalg as la
from scipy import stats
T=pd.read_csv("matrices/tcga_p53_idh_table.csv",index_col=0)
C=pd.read_csv(glob.glob("data/raw/tcga_gbmlgg/*Clinical*.tsi")[0],sep="\t",index_col=0).T
C["age"]=pd.to_numeric(C.years_to_birth,errors="coerce");C["male"]=(C.gender=="male").astype(float)
C["gbm"]=C.histological_type.fillna("").str.contains("gbm|glioblastoma").astype(float)
D=T.join(C[["age","male","gbm","histological_type"]],how="left");print("joined:",D.age.notna().sum(),"of",len(D))
D["idh_i"]=D.idh.astype(float);D["tp_i"]=D.tp53.astype(float)
print("\nIDH x histology counts:");print(pd.crosstab(D.idh.rename("IDH_mut"),D.gbm.map({1:"GBM",0:"LGG"}).rename("histology")).to_string())
print("\nIDH x TP53 within histology:")
for lab,g in [("GBM",D[D.gbm==1]),("LGG",D[D.gbm==0])]:
    print(lab);print(g.groupby(["idh","tp53"])[["p53_all","mod_canon","mod_metab"]].median().round(2).assign(n=g.groupby(["idh","tp53"]).size()).to_string())
def ols(y,cols,d):
    d=d.dropna(subset=[y]+cols);X=np.c_[np.ones(len(d)),d[cols].values];b=la.lstsq(X,d[y].values,rcond=None)[0];res=d[y].values-X@b;se=np.sqrt(np.diag(la.inv(X.T@X)*res.var(ddof=X.shape[1])));return dict(zip(["intercept"]+cols,zip(b,se))),len(d)
for y in ["p53_all","mod_canon","mod_metab"]:
    print(f"\nOLS {y} ~ IDH + TP53 + GBM + age + male + prolif (n=...)")
    r,n=ols(y,["idh_i","tp_i","gbm","age","male","prolif"],D)
    for k,(b,s) in r.items():print(f"   {k:9s} beta={b:+.3f} se={s:.3f} t={b/s:+.1f}")
    print("   n =",n)
print("\nIDH-mut vs wt within strata (p53_all, Mann-Whitney):")
for lab,g in [("GBM only",D[D.gbm==1]),("LGG only",D[D.gbm==0]),("LGG, TP53-wt",D[(D.gbm==0)&(~D.tp53)]),("GBM, TP53-wt",D[(D.gbm==1)&(~D.tp53)])]:
    a,b=g.p53_all[g.idh],g.p53_all[~g.idh]
    print(f"  {lab:13s} n_mut={len(a):3d} n_wt={len(b):3d} diff={a.median()-b.median():+.2f} p={stats.mannwhitneyu(a,b)[1]:.2g}" if len(a)>=3 and len(b)>=3 else f"  {lab}: too few (mut {len(a)}, wt {len(b)})")
print("\nLGG only, IDH x TP53 on p53_all adj age/male/prolif:")
g=D[D.gbm==0].assign(inter=lambda x:x.idh_i*x.tp_i);r,n=ols("p53_all",["idh_i","tp_i","inter","age","male","prolif"],g)
for k,(b,s) in r.items():print(f"   {k:9s} beta={b:+.3f} se={s:.3f} t={b/s:+.1f}")
print("   n =",n)
D.to_csv("matrices/tcga_p53_idh_table_with_clinical.csv")
