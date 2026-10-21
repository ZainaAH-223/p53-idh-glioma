"""CPTAC GBM: histone acetylation index vs p53 output, overall, within IDH-wt, with composition control, and IDH effect on modules. Run from milestone1/."""
import numpy as np, pandas as pd, numpy.linalg as la
from scipy import stats
D=pd.read_csv("matrices/p53_proxy_case_table_with_modules.csv",index_col=0)
for c in ["tp53_mut","idh_mut"]:D[c]=D[c].astype(float)
print("n:",len(D),"| IDH-mut:",int(D.idh_mut.sum()),"| TP53-mut:",int(D.tp53_mut.sum()))
def rk(x):return stats.rankdata(x)
def resid(y,X):
    X=np.c_[np.ones(len(y)),X];return y-X@la.lstsq(X,y,rcond=None)[0]
def sp(a,b,d):
    r,p=stats.spearmanr(d[a],d[b]);return r,p
def partial(a,b,ctrl,d):
    d=d.dropna(subset=[a,b]+ctrl);ra=resid(rk(d[a]),np.column_stack([rk(d[c]) for c in ctrl]));rb=resid(rk(d[b]),np.column_stack([rk(d[c]) for c in ctrl]));r,p=stats.pearsonr(ra,rb);return r,p,len(d)
comp=["immune","vascular","normal_brain","prolif"]
print("\nhist_idx vs outcome (Spearman; partial = rank-residualized on composition)")
for y in ["p53_score","mod_canon","mod_metab"]:
    for lab,s in [("all",D),("IDH-wt",D[D.idh_mut==0]),("TP53-wt",D[D.tp53_mut==0]),("IDH-wt & TP53-wt",D[(D.idh_mut==0)&(D.tp53_mut==0)])]:
        s=s.dropna(subset=["hist_idx",y]);r,p=sp("hist_idx",y,s)
        pr,pp,n=partial("hist_idx",y,comp,s) if len(s)>12 else (np.nan,np.nan,len(s))
        print(f"  {y:10s} {lab:18s} n={len(s):3d} rho={r:+.2f} p={p:.2g} | partial r={pr:+.2f} p={pp:.2g}")
print("\nIDH-mut vs wt in CPTAC GBM (MWU; diff of medians)")
for v in ["hist_idx","p53_score","mod_canon","mod_metab"]:
    a,b=D[v][D.idh_mut==1].dropna(),D[v][D.idh_mut==0].dropna();print(f"  {v:10s} n_mut={len(a)} n_wt={len(b)} diff={a.median()-b.median():+.2f} p={stats.mannwhitneyu(a,b)[1]:.2g}")
