"""TCGA GBMLGG: within IDH-mutant (and IDH-wt) tumors, does promoter methylation of canonical p53 targets track their expression? Run from milestone1/."""
import glob, numpy as np, pandas as pd, numpy.linalg as la
from scipy import stats
D=pd.read_csv("matrices/tcga_p53_idh_table_with_clinical.csv",index_col=0)
Me=pd.read_csv(glob.glob("data/raw/tcga_gbmlgg/*Meth450*Gene*")[0],sep="\t",index_col=0)
R=pd.read_csv(glob.glob("data/raw/tcga_gbmlgg/*RSEM_log2*")[0],sep="\t",index_col=0)
g6=["CDKN1A","MDM2","BAX","BBC3","PMAIP1","GADD45A"];ids=[i for i in D.index if i in Me.columns and i in R.columns];D=D.loc[ids]
def ols_beta(y,X):
    X=np.c_[np.ones(len(y)),X];b=la.lstsq(X,y,rcond=None)[0];res=y-X@b;se=np.sqrt(np.diag(la.inv(X.T@X)*res.var(ddof=X.shape[1])));return b[1],b[1]/se[1]
rows=[]
for grp,mask in [("IDH-mutant",D.idh),("IDH-wild-type",~D.idh)]:
    S=D[mask]
    for g in g6:
        m=Me.loc[g,S.index].astype(float);e=R.loc[g,S.index].astype(float);ok=m.notna()&e.notna()
        r,p=stats.spearmanr(m[ok],e[ok])
        X=np.column_stack([m[ok],S.tp_i[ok],S.gbm[ok].fillna(0),S.age[ok]]);keep=~np.isnan(X).any(1)
        b,t=ols_beta(e[ok].values[keep],X[keep])
        rows.append((grp,g,int(ok.sum()),m[ok].median(),m[ok].quantile(.9)-m[ok].quantile(.1),r,p,b,t))
T=pd.DataFrame(rows,columns=["group","gene","n","median_beta","beta_range_10_90","rho","p","adj_slope","adj_t"])
T["q"]=np.nan
for grp in T.group.unique():
    i=T.group==grp;p=T.loc[i,"p"].values;o=np.argsort(p);q=p[o]*len(p)/np.arange(1,len(p)+1);q=np.minimum.accumulate(q[::-1])[::-1];T.loc[T.index[i][o],"q"]=np.minimum(q,1)
print(T.round(3).to_string(index=False))
# score-level: mean z methylation of the 3 hypermethylated genes vs canonical score within IDH-mut
for grp,mask in [("IDH-mutant",D.idh),("IDH-wild-type",~D.idh)]:
    S=D[mask];M3=Me.loc[["CDKN1A","BBC3","GADD45A"],S.index].T.astype(float);z=((M3-M3.mean())/M3.std()).mean(1)
    ok=z.notna()&S.mod_canon.notna();r,p=stats.spearmanr(z[ok],S.mod_canon[ok])
    X=np.column_stack([z[ok],S.tp_i[ok],S.gbm[ok].fillna(0),S.age[ok],S.prolif[ok]]);keep=~np.isnan(X).any(1);b,t=ols_beta(S.mod_canon[ok].values[keep],X[keep])
    print(f"\n{grp}: methylation (CDKN1A,BBC3,GADD45A mean z) vs canonical score: rho={r:+.2f} p={p:.2g} n={ok.sum()} | adjusted slope={b:+.3f} (t={t:+.1f})")
T.to_csv("matrices/tcga_methylation_vs_expression_within_idh.csv",index=False)
