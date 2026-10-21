"""CCLE: 3-phosphoglycerate and other metabolites vs histone acetylation marks. Run from milestone1/."""
import pandas as pd, numpy as np
from scipy import stats
m=pd.read_csv("data/raw/ccle/CCLE_metabolomics_20190502.csv").set_index("CCLE_ID")
c=pd.read_csv("data/raw/ccle/CCLE_GlobalChromatinProfiling_20181130.csv").set_index("CellLineName")
ids=m.index.intersection(c.index);m=m.loc[ids];c=c.loc[ids]
lin=pd.Series([i.split("_",1)[1] for i in ids],index=ids)
acm=[x for x in c.columns if "ac1" in x]
z=lambda d:(d-d.mean())/d.std()
acidx=z(c[acm]).mean(axis=1)
def bh(p):
    p=np.array(p);o=np.argsort(p);q=p[o]*len(p)/(np.arange(len(p))+1);q=np.minimum.accumulate(q[::-1])[::-1];out=np.empty_like(q);out[o]=np.minimum(q,1);return out
def partial_lineage(x,y):
    d=pd.DataFrame({"x":x,"y":y,"l":lin}).dropna();d=d[d.l.map(d.l.value_counts())>=5]
    R=d[["x","y"]].rank();A=pd.get_dummies(d.l,drop_first=True).astype(float).values;A=np.c_[np.ones(len(A)),A]
    rx=R.x-A@np.linalg.lstsq(A,R.x,rcond=None)[0];ry=R.y-A@np.linalg.lstsq(A,R.y,rcond=None)[0]
    return stats.pearsonr(rx,ry)[0],len(d)
print("cell lines in both:",len(ids),"| lineages:",lin.nunique(),"| acetyl marks used:",len(acm),acm)
pg=m["3-phosphoglycerate"]
r,p=stats.spearmanr(pg,acidx,nan_policy="omit");ra,n=partial_lineage(pg,acidx)
print(f"\n3PG vs histone acetylation index: rho={r:+.3f} p={p:.2g} | lineage-adjusted partial rho={ra:+.3f} n={n}")
rows=[]
for mk in [x for x in c.columns if x.startswith("H")]:
    ok=pd.DataFrame({"a":pg,"b":c[mk]}).dropna()
    if len(ok)>100:r,p=stats.spearmanr(ok.a,ok.b);rows.append((mk,len(ok),r,p))
R=pd.DataFrame(rows,columns=["mark","n","rho","p"]);R["q"]=bh(R.p);print("\n3PG vs each histone mark (top 8 by p):");print(R.sort_values("p").head(8).round(4).to_string(index=False))
# all metabolites vs acetylation index
rows=[]
for met in m.columns[1:]:
    ok=pd.DataFrame({"a":m[met],"b":acidx}).dropna()
    if len(ok)>200:r,p=stats.spearmanr(ok.a,ok.b);rows.append((met,len(ok),r,p))
M=pd.DataFrame(rows,columns=["metabolite","n","rho","p"]);M["q"]=bh(M.p);M=M.sort_values("p");M.to_csv("matrices/ccle_metabolite_vs_histone_acetylation_index.csv",index=False)
print("\nTop metabolites vs histone acetylation index:");print(M.head(8).round(4).to_string(index=False))
print("\n3PG rank among",len(M),"metabolites:",int(M.reset_index(drop=True).index[M.reset_index(drop=True).metabolite=="3-phosphoglycerate"][0])+1)
