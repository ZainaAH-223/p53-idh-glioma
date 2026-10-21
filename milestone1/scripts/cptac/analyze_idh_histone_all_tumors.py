"""Histone acetylation vs IDH status using ALL tumors in the acetylome (not just the 75 with metabolomics). Run from milestone1/."""
import pandas as pd, numpy as np, re
from scipy import stats
A=pd.read_csv("data/raw/cptac_gbm/CPTAC3_Glioblastoma_Multiforme_Acetylome.acetylsite.tmt11.tsv",sep="\t",low_memory=False)
amap=pd.read_csv("matrices/cptac_aliquot_sample_map.csv");a2c=dict(zip(amap["Aliquot ID"],amap["Case ID (Participant ID)"]));a2t=dict(zip(amap["Aliquot ID"],amap["Sample type"]))
cols={c:a2c[c.split(" ")[0]] for c in A.columns if c.endswith(" Log Ratio") and not c.startswith("Unshared") and c.split(" ")[0] in a2c and "umor" in str(a2t.get(c.split(" ")[0],""))}
print("gene column candidates:",[c for c in A.columns if not c.endswith("Log Ratio")][:6],"| tumor columns mapped:",len(cols))
gcol="Gene" if "Gene" in A.columns else A.columns[0]
H=A[A[gcol].astype(str).str.match(r"^(H1|H2A|H2B|H3|H4|HIST|H2AZ|H2AX)")]
H=H[list(cols)].rename(columns=cols);H=H.T[~H.T.index.duplicated()].T
print("histone site rows:",len(H),"| tumors:",H.shape[1])
sub=pd.read_csv("matrices/all_subtypes.v5.1.tsv",sep="\t",index_col=0)
idh=(sub.loc[H.columns,"multiomic"]=="IDH mutant") if set(H.columns)<=set(sub.index) else (sub.reindex(H.columns)["multiomic"]=="IDH mutant")
print("IDH-mutant tumors:",int(idh.sum()),"of",len(idh))
Z=(H.sub(H.mean(axis=1),axis=0)).div(H.std(axis=1),axis=0);idx=Z.mean(axis=0)
nobs=H.notna().sum(axis=0)
print("hist index median IDH-mut %.2f vs wt %.2f | MWU p=%.3g"%(idx[idh].median(),idx[~idh].median(),stats.mannwhitneyu(idx[idh],idx[~idh])[1]))
d=(H.loc[:,idh].median(axis=1)-H.loc[:,~idh].median(axis=1)).dropna()
print("per-site median diff: share higher in IDH-mut = %.2f over %d sites"%((d>0).mean(),len(d)))
print("histone sites observed per tumor: IDH-mut median %d, wt median %d"%(nobs[idh].median(),nobs[~idh].median()))
# per-site tests
rows=[]
for s,r in H.iterrows():
    a=r[idh].dropna();b=r[~idh].dropna()
    if len(a)>=3 and len(b)>=10:rows.append((s,len(a),len(b),a.median()-b.median(),stats.mannwhitneyu(a,b)[1]))
R=pd.DataFrame(rows,columns=["site","n_mut","n_wt","diff","p"]);print("sites tested:",len(R),"| p<0.05:",int((R.p<0.05).sum()),"| diff>0 among p<0.05:",int(((R.p<0.05)&(R['diff']>0)).sum()))
print(R.sort_values("p").head(6).round(3).to_string(index=False))
