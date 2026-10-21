"""TCGA GBMLGG: TP53 mRNA / protein, IDH-mut vs wt, within TP53-wild-type tumors (tests Jiang 2018 route). Run from milestone1/."""
import glob, numpy as np, pandas as pd, numpy.linalg as la
from scipy import stats
D=pd.read_csv("matrices/tcga_p53_idh_table_with_clinical.csv",index_col=0)
R=pd.read_csv(glob.glob("data/raw/tcga_gbmlgg/*RSEM_log2*")[0],sep="\t",index_col=0)
P=pd.read_csv(glob.glob("data/raw/tcga_gbmlgg/*RPPA*Gene*")[0],sep="\t",index_col=0)
D["tp53_mrna"]=R.loc["TP53"].reindex(D.index).astype(float);D["tp53_prot"]=P.loc["TP53"].reindex(D.index).astype(float)
def ols(y,cols,d):
    d=d.dropna(subset=[y]+cols);cols=[c for c in cols if d[c].nunique()>1];X=np.c_[np.ones(len(d)),d[cols].values];b=la.lstsq(X,d[y].values,rcond=None)[0];res=d[y].values-X@b;se=np.sqrt(np.diag(la.inv(X.T@X)*res.var(ddof=X.shape[1])));return b[1],se[1],len(d)
for lab,sub in [("all tumors",D),("TP53-wild-type only",D[~D.tp53]),("TP53-wt, LGG only",D[(~D.tp53)&(D.gbm==0)]),("TP53-mutant only",D[D.tp53])]:
    for v in ["tp53_mrna","tp53_prot"]:
        d=sub.dropna(subset=[v]);a,b=d[v][d.idh],d[v][~d.idh]
        if min(len(a),len(b))<5:print(f"{lab:22s} {v}: too few (mut={len(a)}, wt={len(b)})");continue
        bb,s,n=ols(v,["idh_i","gbm","age","male"],d)
        print(f"{lab:22s} {v:10s} n_mut={len(a):3d} n_wt={len(b):3d} median diff={a.median()-b.median():+.3f} MWU p={stats.mannwhitneyu(a,b)[1]:.2g} | adj beta={bb:+.3f} (t={bb/s:+.1f})")
wt=D[~D.tp53].dropna(subset=["tp53_mrna"])
r,p=stats.spearmanr(wt.tp53_mrna,wt.mod_canon);print(f"\nTP53-wt: TP53 mRNA vs canonical score rho={r:+.2f} p={p:.2g}")
bb,s,n=ols("mod_canon",["idh_i","gbm","age","male","prolif"],wt);b2,s2,_=ols("mod_canon",["idh_i","gbm","age","male","prolif","tp53_mrna"],wt)
print(f"canonical score IDH beta (TP53-wt): {bb:+.3f} (t={bb/s:+.1f}) -> with TP53 mRNA adjusted: {b2:+.3f} (t={b2/s2:+.1f}) n={n}")
