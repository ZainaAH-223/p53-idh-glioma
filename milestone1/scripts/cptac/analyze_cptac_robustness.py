"""Robustness of CPTAC result: histone acetylation index vs canonical p53 score (75 matched cases). Run from milestone1/."""
import pandas as pd, numpy as np, re
from scipy import stats
rng=np.random.default_rng(7)
C=pd.read_csv("matrices/p53_proxy_case_table_with_modules.csv",index_col=0)
X=pd.read_csv("matrices/cptac_matched_sample_feature_matrix.csv",index_col="case_id").loc[C.index]
rna=pd.read_csv("data/raw/cptac_gbm_extra/HS_CPTAC_GBM_rnaseq_fpkm_uq_log2.cct",sep="\t",index_col=0)
P=pd.read_csv("data/raw/cptac_gbm/Proteome/CPTAC3_Glioblastoma_Multiforme_Proteome.tmt11.tsv",sep="\t",index_col=0)
amap=pd.read_csv("matrices/cptac_aliquot_sample_map.csv");a2c=dict(zip(amap["Aliquot ID"],amap["Case ID (Participant ID)"]))
cols={c:a2c[c.split(" ")[0]] for c in P.columns if c.endswith(" Log Ratio") and "Unshared" not in c and c.split(" ")[0] in a2c}
P=P[list(cols)].rename(columns=cols); P=P.loc[:,~P.columns.duplicated()]
def zmean(M): return M.apply(lambda s:(s-s.mean())/s.std()).mean(axis=1)
def canon(genes): g=[x for x in genes if x in rna.index]; R=rna.loc[g,C.index].T; return zmean(R)
def sp(a,b):
    d=pd.concat([a,b],axis=1).dropna(); r,p=stats.spearmanr(d.iloc[:,0],d.iloc[:,1]); return r,p,len(d)
def partial(x,y,Z):
    d=pd.concat([x.rename("x"),y.rename("y"),Z],axis=1).dropna();R=d.rank();A=np.c_[np.ones(len(R)),R[Z.columns].values]
    rx=R.x-A@np.linalg.lstsq(A,R.x,rcond=None)[0];ry=R.y-A@np.linalg.lstsq(A,R.y,rcond=None)[0];r,p=stats.pearsonr(rx,ry);return r,p,len(d)
H=C.hist_idx; Y=C.mod_canon
rows=[]
def add(group,lab,res): rows.append((group,lab,round(res[0],3),float(f"{res[1]:.2g}"),res[2]))
r0=sp(H,Y); add("0 Main","canonical vs histone index (slide)",r0)
# 1 resampling
d=pd.concat([H,Y],axis=1).dropna(); bs=[stats.spearmanr(*d.sample(len(d),replace=True,random_state=int(rng.integers(1e9))).values.T)[0] for _ in range(2000)]
perm=np.mean([abs(stats.spearmanr(d.iloc[:,0],rng.permutation(d.iloc[:,1].values))[0])>=abs(r0[0]) for _ in range(5000)])
loo=[stats.spearmanr(*d.drop(i).values.T)[0] for i in d.index]
print(f"bootstrap 95% CI {np.percentile(bs,2.5):.2f} to {np.percentile(bs,97.5):.2f} | permutation p {perm:.4f} | leave-one-out range {min(loo):.2f} to {max(loo):.2f}")
zz=(d-d.mean())/d.std(); d2=d[(zz.abs()<2.5).all(axis=1)]; add("1 Outliers","drop |z|>2.5 on either axis",sp(d2.iloc[:,0],d2.iloc[:,1]))
add("1 Outliers","Pearson instead of Spearman",(*stats.pearsonr(d.iloc[:,0],d.iloc[:,1]),len(d)))
# 2 subgroups
for lab,m in [("IDH-wild-type only",C.idh_mut==0),("TP53-wild-type only",C.tp53_mut==0),("IDH-wt and TP53-wt",(C.idh_mut==0)&(C.tp53_mut==0))]:
    add("2 Subgroups",lab,sp(H[m],Y[m]))
# 3 histone index definitions
hist=[c for c in X.columns if re.match(r"acetyl:(H1|H2A|H2B|H3|H4|HIST|H2AZ|H2AX)",c)]
Hx=X[hist]; frac=Hx.notna().mean()
add("3 Histone index",f"sites seen in >=80pct of tumours (n={(frac>=.8).sum()})",sp(zmean(Hx.loc[:,frac>=.8]),Y))
add("3 Histone index","median instead of mean",sp(Hx.apply(lambda s:(s-s.mean())/s.std()).median(axis=1),Y))
fam=lambda c: re.match(r"acetyl:([A-Z0-9]+):",c).group(1)
for f,pat in [("H1",r"^H1"),("H2A",r"^(H2A|HIST1H2A|HIST2H2A|H2AF)"),("H2B",r"^(H2B|HIST1H2B|HIST2H2B|H2BF)"),("H3",r"^(H3|HIST1H3|HIST2H3|H3F)"),("H4",r"^(H4|HIST1H4|HIST2H4|HIST4H4)")]:
    cc=[c for c in hist if re.match(pat,fam(c))]
    if len(cc)>=3: add("3 Histone index",f"{f} sites only (n={len(cc)})",sp(zmean(Hx[cc]),Y))
# 4 canonical definitions
add("4 p53 score","canonical without MDM2",sp(H,canon(["CDKN1A","BAX","BBC3","PMAIP1","GADD45A"])))
add("4 p53 score","3KR-validated only (p21, PUMA, NOXA)",sp(H,canon(["CDKN1A","BBC3","PMAIP1"])))
add("4 p53 score","metabolic module (for comparison)",sp(H,C.mod_metab))
for g in ["CDKN1A","MDM2","BAX","BBC3","PMAIP1","GADD45A"]: add("4 p53 score",f"single gene {g}",sp(H,rna.loc[g,C.index]))
# 5 adjustments
comp=C[["immune","vascular","normal_brain"]]
add("5 Adjusted","partial: proliferation",partial(H,Y,C[["prolif"]]))
add("5 Adjusted","partial: immune+vascular+brain",partial(H,Y,comp))
add("5 Adjusted","partial: composition+proliferation",partial(H,Y,C[["immune","vascular","normal_brain","prolif"]]))
add("5 Adjusted","partial: composition+prolif+TP53+IDH",partial(H,Y,C[["immune","vascular","normal_brain","prolif"]].assign(tp=C.tp53_mut.astype(int),idh=C.idh_mut.astype(int))))
hp=[g for g in P.index if re.match(r"^(H1|H2A|H2B|H3|H4|HIST)",str(g))]
hprot=zmean(P.loc[hp].T).reindex(C.index); print("histone proteins in proteome:",len(hp),"| matched cases:",hprot.notna().sum())
add("5 Adjusted","partial: histone PROTEIN abundance",partial(H,Y,hprot.rename("hprot").to_frame()))
add("5 Adjusted","partial: histone protein+composition+prolif",partial(H,Y,C[["immune","vascular","normal_brain","prolif"]].assign(hprot=hprot)))
print("histone protein vs histone acetyl index rho:",round(sp(hprot,H)[0],2),"| histone protein vs canonical:",round(sp(hprot,Y)[0],2))
T=pd.DataFrame(rows,columns=["check","variant","rho","p","n"]); print(T.to_string(index=False))
T.to_csv("matrices/cptac_histone_p53_robustness.csv",index=False)
