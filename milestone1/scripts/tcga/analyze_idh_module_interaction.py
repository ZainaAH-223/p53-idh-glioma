"""IDH x module interaction: does IDH lower the canonical module MORE than the metabolic module?
Within-tumor contrast (canonical minus metabolic) regressed on IDH + covariates = the interaction term. Run from milestone1/."""
import numpy as np, pandas as pd, numpy.linalg as la
from scipy import stats
def ols(y,X,names):
    X=np.c_[np.ones(len(y)),X];b=la.lstsq(X,y,rcond=None)[0];res=y-X@b;n,k=X.shape
    # HC3 robust SE
    XtXi=la.inv(X.T@X);h=np.einsum("ij,jk,ik->i",X,XtXi,X);S=(X*(res/(1-h))[:,None]);V=XtXi@(S.T@S)@XtXi;se=np.sqrt(np.diag(V))
    t=b/se;p=2*stats.t.sf(abs(t),n-k);return dict(zip(["const"]+names,zip(b,se,p))),n
T=pd.read_csv("matrices/tcga_p53_idh_table_with_clinical.csv",index_col=0)
T["contrast"]=T.mod_canon-T.mod_metab
for lab,d,cov in [("TCGA all",T,["tp_i","gbm","age","male","prolif"]),("TCGA TP53-wt",T[~T.tp53],["gbm","age","male","prolif"]),("TCGA TP53-wt LGG",T[(~T.tp53)&(T.gbm==0)],["age","male","prolif"])]:
    d=d.dropna(subset=["contrast","idh_i"]+cov);r,n=ols(d.contrast.values,d[["idh_i"]+cov].values,["idh"]+cov);b,se,p=r["idh"]
    rc,_=ols(d.mod_canon.values,d[["idh_i"]+cov].values,["idh"]+cov);rm,_=ols(d.mod_metab.values,d[["idh_i"]+cov].values,["idh"]+cov)
    print(f"{lab:18s} n={n:3d} (IDH-mut {int(d.idh_i.sum())}) | IDH on canonical {rc['idh'][0]:+.3f} p={rc['idh'][2]:.2g} | metabolic {rm['idh'][0]:+.3f} p={rm['idh'][2]:.2g} | INTERACTION (canon-metab) {b:+.3f} SE {se:.3f} p={p:.2g}")
C=pd.read_csv("matrices/p53_proxy_case_table_with_modules.csv",index_col=0);C["contrast"]=C.mod_canon-C.mod_metab
for lab,d in [("CPTAC all",C),("CPTAC TP53-wt",C[C.tp53_mut==0])]:
    d=d.dropna(subset=["contrast"]);cov=["tp53_mut","prolif"] if lab=="CPTAC all" else ["prolif"]
    r,n=ols(d.contrast.values,d[["idh_mut"]+cov].astype(float).values,["idh"]+cov);b,se,p=r["idh"]
    print(f"{lab:18s} n={n:3d} (IDH-mut {int(d.idh_mut.sum())}) | INTERACTION (canon-metab) {b:+.3f} SE {se:.3f} p={p:.2g}")
