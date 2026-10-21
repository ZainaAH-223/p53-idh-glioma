"""Part 2 (Milestone 3): does low canonical p53 output predict HDAC-inhibitor sensitivity? PRISM Repurposing 19Q4 secondary screen (AUC).
TP53-wild-type lines only. Lineage-adjusted rank partial correlation. Positive control: MDM2 inhibitors. Specificity: compare HDACi to all drugs.
Usage (from milestone1/): python3 analyze_prism_hdaci.py <DEPMAP_DIR> <PRISM_dose_response_csv>"""
import sys, re, numpy as np, pandas as pd
from scipy import stats
D,PR=sys.argv[1],sys.argv[2]
CANON=["CDKN1A","MDM2","BAX","BBC3","PMAIP1","GADD45A"]
METAB=["TIGAR","SCO2","GLS2","SESN1","SESN2","RRM2B","FDXR","TP53I3","PANK1","LPIN1","ALDH4A1"]
f=f"{D}/OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv";hdr=pd.read_csv(f,nrows=0).columns
gcols={re.match(r"(\S+) \(",c).group(1):c for c in hdr if re.match(r"(\S+) \(",c)}
E=pd.read_csv(f,usecols=["ModelID","IsDefaultEntryForMC"]+[gcols[g] for g in CANON+METAB if g in gcols])
E=E[E.IsDefaultEntryForMC=="Yes"].drop_duplicates("ModelID").set_index("ModelID").drop(columns="IsDefaultEntryForMC");E.columns=[re.match(r"(\S+) \(",c).group(1) for c in E.columns]
z=lambda d:(d-d.mean())/d.std()
allm=set();tp=set()
for ch in pd.read_csv(f"{D}/OmicsSomaticMutations.csv",usecols=["ModelID","HugoSymbol","VepImpact","IsDefaultEntryForModel"],chunksize=500000):
    ch=ch[ch.IsDefaultEntryForModel=="Yes"];allm|=set(ch.ModelID);tp|=set(ch[(ch.HugoSymbol=="TP53")&ch.VepImpact.isin(["HIGH","MODERATE"])].ModelID)
wt=[m for m in E.index if m in allm and m not in tp]
E=E.loc[wt];T=pd.DataFrame({"canon":z(E[[g for g in CANON if g in E]]).mean(1),"metab":z(E[[g for g in METAB if g in E]]).mean(1)})
mod=pd.read_csv(f"{D}/Model.csv",usecols=["ModelID","OncotreeLineage"]).set_index("ModelID");T=T.join(mod)
print(f"TP53-wild-type lines with expression: {len(T)} | canonical genes {sum(g in E for g in CANON)}/6, metabolic {sum(g in E for g in METAB)}/11")
P=pd.read_csv(PR,usecols=lambda c:c in ["depmap_id","broad_id","name","moa","target","auc","screen_id"],low_memory=False).dropna(subset=["auc","depmap_id","name"])
A=P.groupby(["name","depmap_id"]).auc.median().unstack(0)  # lines x drugs
moa=P.drop_duplicates("name").set_index("name").moa.fillna("")
A=A.loc[A.index.intersection(T.index)];print(f"lines with PRISM + expression + TP53-wt: {len(A)} | drugs: {A.shape[1]}")
def partial(x,y,lin):
    o=pd.DataFrame({"x":x,"y":y,"l":lin}).dropna();o=o[o.l.map(o.l.value_counts())>=5]
    if len(o)<40: return np.nan,np.nan,len(o)
    R=o[["x","y"]].rank();L=pd.get_dummies(o.l,drop_first=True).astype(float).values;L=np.c_[np.ones(len(L)),L]
    rx=R.x-L@np.linalg.lstsq(L,R.x,rcond=None)[0];ry=R.y-L@np.linalg.lstsq(L,R.y,rcond=None)[0];r,p=stats.pearsonr(rx,ry);return r,p,len(o)
rows=[]
for d in A.columns:
    if A[d].notna().sum()<60: continue
    rc,pc,n=partial(T.canon.reindex(A.index),A[d],T.OncotreeLineage.reindex(A.index));rm,pm,_=partial(T.metab.reindex(A.index),A[d],T.OncotreeLineage.reindex(A.index))
    rows.append((d,moa.get(d,""),n,rc,pc,rm,pm))
R=pd.DataFrame(rows,columns=["drug","moa","n","r_canon","p_canon","r_metab","p_metab"])
R["q_canon"]=stats.false_discovery_control(R.p_canon.fillna(1))
R["class"]=np.where(R.moa.str.contains("HDAC",case=False),"HDAC inhibitor",np.where(R.moa.str.contains("MDM",case=False),"MDM2 inhibitor (positive control)","other"))
R.to_csv("matrices/prism_canonical_vs_auc_all_drugs.csv",index=False)
print("\nPrediction: low canonical -> more sensitive (lower AUC) -> r_canon > 0. Lineage-adjusted rank partial r.")
for cls in ["MDM2 inhibitor (positive control)","HDAC inhibitor"]:
    s=R[R["class"]==cls].sort_values("r_canon",ascending=False);print(f"\n== {cls}: {len(s)} drugs");print(s[["drug","n","r_canon","p_canon","q_canon","r_metab","p_metab"]].round(3).to_string(index=False))
o=R[R["class"]=="other"].r_canon.dropna();h=R[R["class"]=="HDAC inhibitor"]
print(f"\nAll other drugs: median r_canon={o.median():+.3f} (IQR {o.quantile(.25):+.3f} to {o.quantile(.75):+.3f}, n={len(o)})")
if len(h):
    print(f"HDAC inhibitors: median r_canon={h.r_canon.median():+.3f} | vs other drugs MWU p={stats.mannwhitneyu(h.r_canon.dropna(),o)[1]:.2g}")
    print(f"HDAC canonical vs metabolic (paired over drugs): median r_canon-r_metab={(h.r_canon-h.r_metab).median():+.3f}, Wilcoxon p={stats.wilcoxon(h.dropna().r_canon,h.dropna().r_metab)[1]:.2g}" if len(h)>=6 else "")
    hd=A[h.drug].apply(z).mean(1).rename("hdaci");g=T.join(hd,how="inner");gb=g[g.OncotreeLineage=="CNS/Brain"].dropna()
    if len(gb)>=8: r,p=stats.spearmanr(gb.canon,gb.hdaci);print(f"CNS/Brain lines only: mean-z HDACi AUC vs canonical rho={r:+.2f} p={p:.2g} n={len(gb)}")
