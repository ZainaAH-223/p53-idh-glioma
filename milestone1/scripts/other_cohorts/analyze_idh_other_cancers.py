"""TCGA LAML and CHOL: is the canonical p53-target score lower in IDH1/2-mutant tumors? Run from milestone1/."""
import glob, numpy as np, pandas as pd, numpy.linalg as la
from scipy import stats
CANON=["CDKN1A","MDM2","BAX","BBC3","PMAIP1","GADD45A"]
METAB=["TIGAR","C12orf5","SCO2","GLS2","SESN1","SESN2","RRM2B","FDXR","TP53I3","PANK1","LPIN1","ALDH4A1"]
def score(R,genes):
    g=[x for x in genes if x in R.index];Z=R.loc[g].T;Z=(Z-Z.mean())/Z.std();return Z.mean(1),g
rows=[]
for c in ["LAML","CHOL"]:
    rf=glob.glob(f"data/raw/tcga_laml_chol/*{c}*RNAseq*")[0];mf=glob.glob(f"data/raw/tcga_laml_chol/*{c}*Mutation*")[0]
    R=pd.read_csv(rf,sep="\t",index_col=0,compression="gzip" if rf.endswith(".gz") else None).astype(float)
    M=pd.read_csv(mf,sep="\t",index_col=0)
    print(f"\n=== {c}: RNA {R.shape[1]} samples, mutation {M.shape[1]} samples; genes in mutation file: IDH1={'IDH1' in M.index} IDH2={'IDH2' in M.index} TP53={'TP53' in M.index}")
    ids=[s for s in M.columns if s in R.columns];print("  matched samples:",len(ids))
    idh=sum((M.loc[g,ids]>0) for g in ["IDH1","IDH2"] if g in M.index)>0
    tp=(M.loc["TP53",ids]>0) if "TP53" in M.index else pd.Series(False,index=ids)
    can,gc=score(R[ids],CANON);met,gm=score(R[ids],METAB)
    print(f"  IDH-mutant: {int(idh.sum())} | TP53-mutant: {int(tp.sum())} | canonical genes used: {len(gc)} | metabolic genes used: {len(gm)}")
    for name,s in [("canonical",can),("metabolic",met)]:
        a,b=s[idh],s[~idh]
        if idh.sum()<3: print(f"  {name}: too few IDH-mutant"); continue
        p=stats.mannwhitneyu(a,b)[1]
        X=np.c_[np.ones(len(ids)),idh.astype(float),tp.astype(float)];y=s.values;bb=la.lstsq(X,y,rcond=None)[0];res=y-X@bb;se=np.sqrt(np.diag(la.inv(X.T@X)*res.var(ddof=3)))
        print(f"  {name:9s} median IDH-mut minus wt = {a.median()-b.median():+.2f}  MWU p={p:.2g} | adjusted for TP53: beta={bb[1]:+.3f} (t={bb[1]/se[1]:+.1f})")
        rows.append((c,name,int(idh.sum()),int((~idh).sum()),a.median()-b.median(),p,bb[1],bb[1]/se[1]))
    for g in gc:
        e=R.loc[g,ids];print(f"     {g:7s} IDH-mut minus wt = {e[idh].median()-e[~idh].median():+.2f}  p={stats.mannwhitneyu(e[idh],e[~idh])[1]:.2g}") if idh.sum()>=3 else None
pd.DataFrame(rows,columns=["cancer","module","n_mut","n_wt","median_diff","p","beta_adj_tp53","t"]).to_csv("matrices/tcga_laml_chol_idh_p53.csv",index=False)
