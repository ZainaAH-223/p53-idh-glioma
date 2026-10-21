"""CCLE: p53-output score, TP53 status, and metabolite/histone-acetylation relationships.
Big DepMap files are read from DEPMAP_DIR (not copied into repo). Run from milestone1/:  python3 analyze_ccle_p53_split.py <DEPMAP_DIR>"""
import sys, re, numpy as np, pandas as pd
from scipy import stats
D=sys.argv[1] if len(sys.argv)>1 else "."
TARGETS=["CDKN1A","MDM2","BAX","GADD45A","BBC3","PMAIP1","TP53I3","SESN1","ZMAT3","XPC","DDB2","FAS","TNFRSF10B","BTG2","RRM2B"]
hdr=pd.read_csv(f"{D}/OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv",nrows=0).columns
gcols={re.match(r"(\S+) \(",c).group(1):c for c in hdr if re.match(r"(\S+) \(",c)}
use=["ModelID","IsDefaultEntryForMC"]+[gcols[g] for g in TARGETS if g in gcols]+[gcols["TP53"]]
E=pd.read_csv(f"{D}/OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv",usecols=use)
E=E[E.IsDefaultEntryForMC=="Yes"].drop_duplicates("ModelID").set_index("ModelID").drop(columns="IsDefaultEntryForMC")
E.columns=[re.match(r"(\S+) \(",c).group(1) for c in E.columns]
tg=[g for g in TARGETS if g in E.columns]
p53score=((E[tg]-E[tg].mean())/E[tg].std()).mean(axis=1)
chunks=pd.read_csv(f"{D}/OmicsSomaticMutations.csv",usecols=["ModelID","HugoSymbol","ProteinChange","VepImpact","IsDefaultEntryForModel"],chunksize=500000)
allm=set();tp=set();idh=set()
for ch in chunks:
    ch=ch[ch.IsDefaultEntryForModel=="Yes"];allm|=set(ch.ModelID)
    t=ch[(ch.HugoSymbol=="TP53")&ch.VepImpact.isin(["HIGH","MODERATE"])];tp|=set(t.ModelID)
    i=ch[ch.HugoSymbol.isin(["IDH1","IDH2"])&ch.ProteinChange.fillna("").str.contains(r"R132|R172")];idh|=set(i.ModelID)
print("tg genes:",len(tg),"| models with expression:",len(E),"| models with mutation calls:",len(allm),"| TP53-mut:",len(tp&allm),"| IDH-hotspot:",len(idh))
mod=pd.read_csv(f"{D}/Model.csv",usecols=["ModelID","OncotreeLineage","OncotreePrimaryDisease"]).set_index("ModelID")
m=pd.read_csv("data/raw/ccle/CCLE_metabolomics_20190502.csv").set_index("DepMap_ID")
c=pd.read_csv("data/raw/ccle/CCLE_GlobalChromatinProfiling_20181130.csv").set_index("BroadID")
acm=[x for x in c.columns if "ac1" in x];z=lambda d:(d-d.mean())/d.std()
T=pd.DataFrame({"p53_score":p53score}).join(mod)
T["tp53_mut"]=[(i in tp) if i in allm else np.nan for i in T.index]
T["acidx"]=z(c[acm]).mean(axis=1);T["pg3"]=m["3-phosphoglycerate"];T["pantothenate"]=m["pantothenate"];T["twohg"]=m["2-hydroxyglutarate"]
T["idh_hot"]=[i in idh for i in T.index]
T.to_csv("matrices/ccle_p53_split_table.csv")
def sp(a,b,d):
    o=d[[a,b]].dropna();return (*stats.spearmanr(o[a],o[b]),len(o)) if len(o)>20 else (np.nan,np.nan,len(o))
def plin(a,b,d):
    o=d[[a,b,"OncotreeLineage"]].dropna();o=o[o.OncotreeLineage.map(o.OncotreeLineage.value_counts())>=5]
    R=o[[a,b]].rank();A=pd.get_dummies(o.OncotreeLineage,drop_first=True).astype(float).values;A=np.c_[np.ones(len(A)),A]
    rx=R[a]-A@np.linalg.lstsq(A,R[a],rcond=None)[0];ry=R[b]-A@np.linalg.lstsq(A,R[b],rcond=None)[0];return stats.pearsonr(rx,ry)[0],len(o)
V=T.dropna(subset=["tp53_mut","p53_score"]);V=V.assign(tp53_mut=V.tp53_mut.astype(bool))
print(f"\nVALIDATION p53_score: mut median={V.p53_score[V.tp53_mut].median():.2f} (n={V.tp53_mut.sum()}) wt={V.p53_score[~V.tp53_mut].median():.2f} (n={(~V.tp53_mut).sum()}) MWU p={stats.mannwhitneyu(V.p53_score[V.tp53_mut],V.p53_score[~V.tp53_mut])[1]:.2g}")
print("lines with metabolome+histone+p53+TP53 status:",len(T.dropna(subset=["pg3","acidx","p53_score","tp53_mut"])))
T2=T.assign(tp53_mut=T.tp53_mut)
for a,b in [("pg3","acidx"),("pantothenate","acidx"),("pg3","p53_score"),("pantothenate","p53_score"),("acidx","p53_score"),("twohg","acidx")]:
    print(f"\n{a} vs {b}")
    for lab,d in [("all",T2),("TP53 wt",T2[T2.tp53_mut==False]),("TP53 mut",T2[T2.tp53_mut==True])]:
        r,p,n=sp(a,b,d);ra,na=plin(a,b,d) if len(d)>60 else (np.nan,0);print(f"  {lab:9s} rho={r:+.3f} p={p:.2g} n={n} | lineage-adj {ra:+.3f}")
g=T2[T2.OncotreeLineage=="CNS/Brain"];print("\nCNS/Brain lines with metab+histone:",len(g.dropna(subset=['pg3','acidx'])),"| TP53 status known:",g.tp53_mut.notna().sum())
