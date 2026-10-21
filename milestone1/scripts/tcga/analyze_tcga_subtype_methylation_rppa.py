"""TCGA GBMLGG: (1) IDH effect adjusted for molecular subtype surrogates; (2) promoter methylation of p53 module genes; (3) RPPA protein checks. Run from milestone1/."""
import glob, numpy as np, pandas as pd, numpy.linalg as la
from scipy import stats
D=pd.read_csv("matrices/tcga_p53_idh_table_with_clinical.csv",index_col=0)
M=pd.read_csv(glob.glob("data/raw/tcga_gbmlgg/*MutSig2CV*")[0],sep="\t",index_col=0)
S=pd.read_csv(glob.glob("data/raw/tcga_gbmlgg/*Focal*threshold*")[0],sep="\t",index_col=0);S.index=S.index.str.strip()
for g in ["ATRX","CIC","PTEN","EGFR","NF1"]:D[g.lower()+"_mut"]=(M.loc[g].reindex(D.index)>0).astype(float)
D["egfr_amp"]=(S.loc["7p11.2"].reindex(D.index)>0).astype(float);D["cdk4_amp"]=(S.loc["12q14.1"].reindex(D.index)>0).astype(float);D["mdm2_amp"]=(S.loc["12q15"].reindex(D.index)>0).astype(float)
print("n tumors:",len(D),"| ATRX-mut:",int(D.atrx_mut.sum()),"| CIC-mut:",int(D.cic_mut.sum()),"| EGFR amp:",int(D.egfr_amp.sum()),"| CDK4 amp:",int(D.cdk4_amp.sum()),"| MDM2 amp (12q15):",int(D.mdm2_amp.sum()))
def ols(y,cols,d):
    d=d.dropna(subset=[y]+cols);X=np.c_[np.ones(len(d)),d[cols].values];b=la.lstsq(X,d[y].values,rcond=None)[0];res=d[y].values-X@b;se=np.sqrt(np.diag(la.inv(X.T@X)*res.var(ddof=X.shape[1])));return dict(zip(["intercept"]+cols,zip(b,se))),len(d)
base=["idh_i","tp_i","gbm","age","male","prolif"];sub=["atrx_mut","cic_mut","egfr_amp","cdk4_amp","mdm2_amp"]
print("\n== 1. IDH coefficient with progressively more adjustment (outcome: p53_all | mod_canon)")
for y in ["p53_all","mod_canon"]:
    for lab,cols in [("base (IDH,TP53,GBM,age,sex,prolif)",base),("+ subtype surrogates (ATRX,CIC,EGFR amp,CDK4 amp,MDM2 amp)",base+sub)]:
        r,n=ols(y,cols,D);b,s=r["idh_i"];bt,st=r["tp_i"];print(f"  {y:9s} {lab:62s} IDH beta={b:+.3f} (t={b/s:+.1f}) | TP53 beta={bt:+.3f} | n={n}")
print("\n   IDH-mut vs wt within subtype surrogates (p53_all):")
for lab,g in [("TP53-wt & ATRX-wt",D[(~D.tp53)&(D.atrx_mut==0)]),("ATRX-mut",D[D.atrx_mut==1]),("CIC-mut (oligo-type)",D[D.cic_mut==1]),("EGFR amp",D[D.egfr_amp==1]),("no EGFR amp",D[D.egfr_amp==0])]:
    a,b=g.p53_all[g.idh],g.p53_all[~g.idh];print(f"   {lab:22s} n_mut={len(a):3d} n_wt={len(b):3d}"+(f" diff={a.median()-b.median():+.2f} p={stats.mannwhitneyu(a,b)[1]:.2g}" if min(len(a),len(b))>=5 else " (too few)"))
print("\n== 2. Promoter methylation of canonical p53-module genes (HM450K, gene-level beta)")
Me=pd.read_csv(glob.glob("data/raw/tcga_gbmlgg/*Meth450*Gene*")[0],sep="\t",index_col=0)
g6=["CDKN1A","MDM2","BAX","BBC3","PMAIP1","GADD45A"];ids=[i for i in D.index if i in Me.columns]
print("tumors with methylation+RNA+mutation:",len(ids))
W=D.loc[ids].copy();ME=Me.loc[g6,ids].T.astype(float);W["meth_mean"]=((ME-ME.mean())/ME.std()).mean(axis=1)
r,p=stats.spearmanr(W.meth_mean,W.mod_canon);print(f"  mean canonical-gene methylation vs canonical score: rho={r:+.2f} p={p:.2g}")
a,b=W.meth_mean[W.idh],W.meth_mean[~W.idh];print(f"  methylation IDH-mut vs wt: diff={a.median()-b.median():+.2f} (z units) p={stats.mannwhitneyu(a,b)[1]:.2g} (n_mut={len(a)}, n_wt={len(b)})")
for lab,cols in [("without methylation",base),("with methylation",base+["meth_mean"])]:
    rr,n=ols("mod_canon",cols,W);bb,s=rr["idh_i"];print(f"  mod_canon ~ {lab:20s}: IDH beta={bb:+.3f} (t={bb/s:+.1f}) n={n}")
print("  per-gene: methylation IDH-mut minus wt | rho(meth, expression within wt)")
Rn=pd.read_csv(glob.glob("data/raw/tcga_gbmlgg/*RSEM_log2*")[0],sep="\t",index_col=0)
for g in g6:
    d=Me.loc[g,ids].astype(float);a,b=d[W.idh],d[~W.idh];e=Rn.loc[g].reindex(ids).astype(float);rr,pp=stats.spearmanr(d[~W.idh],e[~W.idh],nan_policy="omit");print(f"   {g:7s} dmeth={a.median()-b.median():+.3f} p={stats.mannwhitneyu(a.dropna(),b.dropna())[1]:.2g} | rho(meth,expr; IDH-wt)={rr:+.2f}")
print("\n== 3. RPPA protein levels")
P=pd.read_csv(glob.glob("data/raw/tcga_gbmlgg/*RPPA*Gene*")[0],sep="\t",index_col=0);pid=[i for i in D.index if i in P.columns];V=D.loc[pid]
rows=[]
for g in ["TP53","BAX","TIGAR","ACACA","PCNA","CDKN1B","TP53BP1","CHEK2","ATM","FASN","G6PD","PDK1","MTOR"]:
    if g in P.index:
        v=P.loc[g,pid].astype(float);a,b=v[V.idh],v[~V.idh];ta,tb=v[V.tp53],v[~V.tp53]
        rows.append((g,a.median()-b.median(),stats.mannwhitneyu(a.dropna(),b.dropna())[1],ta.median()-tb.median(),stats.mannwhitneyu(ta.dropna(),tb.dropna())[1],stats.spearmanr(v,V.p53_all,nan_policy="omit")[0]))
print(pd.DataFrame(rows,columns=["protein","IDHmut-wt","p_IDH","TP53mut-wt","p_TP53","rho_with_p53score"]).round(3).to_string(index=False))
W.to_csv("matrices/tcga_p53_idh_methylation_table.csv")
