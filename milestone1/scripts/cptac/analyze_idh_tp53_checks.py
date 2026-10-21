"""IDH-mutant vs wt metabolome; TP53 mut vs wt p53-output score. Run from milestone1/."""
import pandas as pd, numpy as np
from scipy import stats
X=pd.read_csv("matrices/cptac_matched_sample_feature_matrix.csv",index_col="case_id")
D=pd.read_csv("matrices/p53_proxy_case_table.csv",index_col=0)
sub=pd.read_csv("matrices/all_subtypes.v5.1.tsv",sep="\t",index_col=0)
rna=pd.read_csv("data/raw/cptac_gbm_extra/HS_CPTAC_GBM_rnaseq_fpkm_uq_log2.cct",sep="\t",index_col=0)
idh=(sub.loc[D.index,"multiomic"]=="IDH mutant")
print("IDH-mutant (subtype file):",idh.sum(),"| wt:",(~idh).sum())
def bh(p):
    p=np.array(p);o=np.argsort(p);r=np.empty_like(o);r[o]=np.arange(len(p));q=p[o]*len(p)/(np.arange(len(p))+1)
    q=np.minimum.accumulate(q[::-1])[::-1];out=np.empty_like(q);out[o]=np.minimum(q,1);return out
rows=[]
for m in [c for c in X.columns if c.startswith("metabolite:")]:
    a=X.loc[idh,m].dropna();b=X.loc[~idh,m].dropna()
    if len(a)>=3 and len(b)>=10:
        u,p=stats.mannwhitneyu(a,b,alternative="two-sided"); rows.append((m[11:],len(a),len(b),a.median()-b.median(),p))
R=pd.DataFrame(rows,columns=["metabolite","n_mut","n_wt","median_diff","p"]);R["q_BH"]=bh(R.p);R=R.sort_values("p")
R.to_csv("matrices/idh_mut_vs_wt_metabolites.csv",index=False)
print(R.head(10).to_string(index=False))
for k in ["2-hydroxyglutaric acid","citric acid","citrate","3-phosphoglycerate"]:
    s=R[R.metabolite.str.lower()==k]
    if len(s):print("\nTARGET",s.to_string(index=False,header=False))
print("\n-- TP53 mut vs wt --")
mut=D.tp53_mut
a,b=D.loc[mut,"p53_score"],D.loc[~mut,"p53_score"]
u,p=stats.mannwhitneyu(a,b);print(f"p53_score median mut={a.median():.2f} (n={len(a)}) wt={b.median():.2f} (n={len(b)}) MWU p={p:.3g}")
g=["CDKN1A","MDM2","BAX","GADD45A","BBC3","PMAIP1","TP53I3","SESN1","ZMAT3","XPC","DDB2","FAS","TNFRSF10B","BTG2","RRM2B"]
for x in g:
    if x in rna.index:
        v=rna.loc[x,D.index];u,p=stats.mannwhitneyu(v[mut],v[~mut]);print(f"  {x:9s} mut-wt={v[mut].median()-v[~mut].median():+.2f} p={p:.3g}")
v=rna.loc["TP53",D.index];print("TP53 RNA mut-wt",round(v[mut].median()-v[~mut].median(),2))
print("\nIDH-mut vs wt p53_score:",stats.mannwhitneyu(D.p53_score[idh],D.p53_score[~idh])[1],"| hist_idx:",stats.mannwhitneyu(D.hist_idx[idh],D.hist_idx[~idh])[1])
