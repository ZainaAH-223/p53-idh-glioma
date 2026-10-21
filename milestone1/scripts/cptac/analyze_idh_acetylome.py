"""IDH-mutant (n=6) vs wild-type acetyl-site comparison in CPTAC GBM. Run from milestone1/."""
import pandas as pd, numpy as np, re
from scipy import stats
X=pd.read_csv("matrices/cptac_matched_sample_feature_matrix.csv",index_col="case_id")
sub=pd.read_csv("matrices/all_subtypes.v5.1.tsv",sep="\t",index_col=0)
idh=(sub.loc[X.index,"multiomic"]=="IDH mutant")
ac=[c for c in X.columns if c.startswith("acetyl:")]
def bh(p):
    p=np.array(p);o=np.argsort(p);q=p[o]*len(p)/(np.arange(len(p))+1);q=np.minimum.accumulate(q[::-1])[::-1];out=np.empty_like(q);out[o]=np.minimum(q,1);return out
rows=[]
for c in ac:
    a=X.loc[idh,c].dropna();b=X.loc[~idh,c].dropna()
    if len(a)>=3 and len(b)>=20:
        u,p=stats.mannwhitneyu(a,b,alternative="two-sided");rows.append((c,c.split(":")[1],len(a),len(b),a.median()-b.median(),p))
R=pd.DataFrame(rows,columns=["site","gene","n_mut","n_wt","median_diff","p"]);R["q"]=bh(R.p);R=R.sort_values("p");R.to_csv("matrices/idh_mut_vs_wt_acetyl_sites.csv",index=False)
print("sites tested:",len(R),"| q<0.05:",int((R.q<0.05).sum()),"| q<0.1:",int((R.q<0.1).sum()),"| p<0.001:",int((R.p<0.001).sum()),"(expected by chance ~%d)"%round(len(R)*0.001))
print("\nTop 15:");print(R.head(15).round(4).to_string(index=False))
hist=R.site.str.match(r"acetyl:(H1|H2A|H2B|H3|H4|HIST|H2AZ|H2AX)")
print(f"\nHistone sites tested: {hist.sum()} | median diff mean: {R.median_diff[hist].mean():+.3f} | share higher in IDH-mut: {(R.median_diff[hist]>0).mean():.2f} | non-histone share higher: {(R.median_diff[~hist]>0).mean():.2f}")
print("histone sites p<0.05:",int((R.p[hist]<0.05).sum()),"of",int(hist.sum()))
print("\nMetabolic enzyme / acetyl-CoA related genes with p<0.05:");print(R[R.gene.isin(["ME3","ACLY","ACSS2","PDHA1","PDHB","DLAT","CS","IDH1","IDH2","IDH3A","ACO2","SIRT3","SIRT1","EP300","CREBBP","TP53BP1","HDAC1"])&(R.p<0.05)].round(4).to_string(index=False))
print("\nME3 K181:",R[R.site.str.contains("ME3.*k181")].round(4).to_string(index=False,header=False))
