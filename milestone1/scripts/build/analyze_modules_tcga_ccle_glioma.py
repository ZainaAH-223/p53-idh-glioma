"""(A) p53 modules in CPTAC; (B) TCGA GBMLGG IDH x TP53; (C) CCLE glioma-only histone marks. Run from milestone1/ (needs DepMap files path as argv[1])."""
import sys, re, glob, numpy as np, pandas as pd
from scipy import stats
DEP=sys.argv[1] if len(sys.argv)>1 else "."
def bh(p):
    p=np.array(p,float);o=np.argsort(p);q=p[o]*len(p)/(np.arange(len(p))+1);q=np.minimum.accumulate(q[::-1])[::-1];out=np.empty_like(q);out[o]=np.minimum(q,1);return out
CANON=["CDKN1A","MDM2","BAX","BBC3","PMAIP1","GADD45A"]
METAB=["TIGAR|C12orf5","SCO2","GLS2","SESN1","SESN2","RRM2B","FDXR","TP53I3","PANK1","LPIN1","ALDH4A1"]
def pick(rna,names):
    out=[]
    for n in names:
        for alt in n.split("|"):
            if alt in rna.index:out.append(alt);break
    return out
def zscore_mean(rna,genes,cols):
    R=rna.loc[genes,cols].T.astype(float);return ((R-R.mean())/R.std()).mean(axis=1)
def partial(x,y,zs,d):
    d=d[[x,y]+zs].dropna();R=d.rank();A=np.c_[np.ones(len(R)),R[zs].values]
    rx=R[x]-A@np.linalg.lstsq(A,R[x],rcond=None)[0];ry=R[y]-A@np.linalg.lstsq(A,R[y],rcond=None)[0];return stats.pearsonr(rx,ry)
print("="*20,"A. CPTAC: two p53 modules")
D=pd.read_csv("matrices/p53_proxy_case_table_with_composition.csv",index_col=0)
rna=pd.read_csv("data/raw/cptac_gbm_extra/HS_CPTAC_GBM_rnaseq_fpkm_uq_log2.cct",sep="\t",index_col=0)
cg,mg=pick(rna,CANON),pick(rna,METAB);print("canonical genes:",cg,"\nmetabolic/stress genes:",mg)
D["mod_canon"]=zscore_mean(rna,cg,D.index);D["mod_metab"]=zscore_mean(rna,mg,D.index)
for mname in ["mod_canon","mod_metab","p53_score"]:
    a,b=D[mname][D.tp53_mut],D[mname][~D.tp53_mut];print(f"  {mname:10s} TP53 mut-wt median {a.median()-b.median():+.2f} MWU p={stats.mannwhitneyu(a,b)[1]:.2g}")
cov=["immune","vascular","normal_brain","prolif"]
print("\n  correlations (all | TP53-wt only) raw rho; adjusted for composition+prolif:")
for mname in ["mod_canon","mod_metab"]:
    for y in ["hist_idx","pg3","me3_k181"]:
        d=D[[mname,y]].dropna();r,p=stats.spearmanr(d[mname],d[y]);ra,pa=partial(mname,y,cov,D)
        dw=D[~D.tp53_mut][[mname,y]].dropna();rw,pw=stats.spearmanr(dw[mname],dw[y])
        print(f"  {mname:9s} vs {y:9s}: all rho={r:+.2f} (p={p:.2g}, adj {ra:+.2f} p={pa:.2g}) | TP53-wt rho={rw:+.2f} (p={pw:.2g}, n={len(dw)})")
D.to_csv("matrices/p53_proxy_case_table_with_modules.csv")
print("\n"+"="*20,"B. TCGA GBMLGG: IDH x TP53")
R=pd.read_csv(glob.glob("data/raw/tcga_gbmlgg/*RSEM_log2.cct.gz")[0],sep="\t",index_col=0)
M=pd.read_csv(glob.glob("data/raw/tcga_gbmlgg/*MutSig2CV.cbt.gz")[0],sep="\t",index_col=0)
s=sorted(set(R.columns)&set(M.columns));idh=((M.loc["IDH1",s]>0)|(M.loc["IDH2",s]>0)).astype(bool);tp=(M.loc["TP53",s]>0).astype(bool)
print("samples with RNA+mutations:",len(s),"| IDH-mut:",int(idh.sum()),"| TP53-mut:",int(tp.sum()))
print(pd.crosstab(idh.rename("IDH_mut"),tp.rename("TP53_mut")).to_string())
cgT,mgT=pick(R,CANON),pick(R,METAB)
T=pd.DataFrame({"idh":idh,"tp53":tp});T["p53_all"]=zscore_mean(R,pick(R,["CDKN1A","MDM2","BAX","GADD45A","BBC3","PMAIP1","TP53I3","SESN1","ZMAT3","XPC","DDB2","FAS","TNFRSF10B","BTG2","RRM2B"]),s)
T["mod_canon"]=zscore_mean(R,cgT,s);T["mod_metab"]=zscore_mean(R,mgT,s)
PR=pick(R,["MKI67","PCNA","TOP2A","MCM2","CCNB1","CDK1","AURKA","BIRC5","UBE2C","CENPF"]);T["prolif"]=zscore_mean(R,PR,s)
print("\nTP53 mut vs wt score validation (all TCGA):",{k:f"{T[k][T.tp53].median()-T[k][~T.tp53].median():+.2f} p={stats.mannwhitneyu(T[k][T.tp53],T[k][~T.tp53])[1]:.2g}" for k in ["p53_all","mod_canon","mod_metab"]})
print("\nMedian scores by group (IDH/TP53):");print(T.groupby(["idh","tp53"])[["p53_all","mod_canon","mod_metab","prolif"]].median().round(2).assign(n=T.groupby(["idh","tp53"]).size()).to_string())
for k in ["p53_all","mod_canon","mod_metab"]:
    print(f"\n{k}: IDH-mut vs wt, within TP53-wt:",f"{T[k][T.idh&~T.tp53].median()-T[k][~T.idh&~T.tp53].median():+.2f} p={stats.mannwhitneyu(T[k][T.idh&~T.tp53],T[k][~T.idh&~T.tp53])[1]:.2g}","| within TP53-mut:",f"{T[k][T.idh&T.tp53].median()-T[k][~T.idh&T.tp53].median():+.2f} p={stats.mannwhitneyu(T[k][T.idh&T.tp53],T[k][~T.idh&T.tp53])[1]:.2g}")
Ts=T.assign(idh_i=T.idh.astype(int),tp_i=T.tp53.astype(int));import numpy.linalg as la
print("\nIDH x TP53 interaction OLS on p53_all (adj prolif):")
X=np.c_[np.ones(len(Ts)),Ts.idh_i,Ts.tp_i,Ts.idh_i*Ts.tp_i,Ts.prolif];y=Ts.p53_all.values;b=la.lstsq(X,y,rcond=None)[0];res=y-X@b;se=np.sqrt(np.diag(la.inv(X.T@X)*res.var(ddof=X.shape[1])))
for nme,bb,ss in zip(["intercept","IDH","TP53","IDHxTP53","prolif"],b,se):print(f"   {nme:9s} beta={bb:+.3f} se={ss:.3f} t={bb/ss:+.1f}")
genes={"supply":["ACLY","ACSS2","PDHA1","PDHB","DLAT","CS","SLC25A1","ACACA","ACAT1","PANK1","PANK2","PANK3"],"writers":["EP300","CREBBP","KAT2A","KAT2B","KAT5","KAT6A","KAT7","KAT8"],"erasers":["SIRT1","SIRT2","SIRT3","HDAC1","HDAC2","HDAC3","HDAC6","HDAC8"]}
rows=[]
for grp,gl in genes.items():
    for g in gl:
        if g in R.index:
            a,b2=R.loc[g,s][idh].astype(float),R.loc[g,s][~idh].astype(float);rows.append((grp,g,a.median()-b2.median(),stats.mannwhitneyu(a,b2)[1]))
G=pd.DataFrame(rows,columns=["group","gene","median_diff_IDHmut_minus_wt","p"]);G["q"]=bh(G.p);G.to_csv("matrices/tcga_idh_mut_vs_wt_enzymes.csv",index=False)
print("\nIDH-mut vs wt enzyme expression (TCGA, unadjusted; top by p):");print(G.sort_values("p").head(10).round(4).to_string(index=False))
T.to_csv("matrices/tcga_p53_idh_table.csv")
print("\n"+"="*20,"C. CCLE glioma-only, per histone mark")
Tc=pd.read_csv("matrices/ccle_p53_split_table.csv",index_col=0)
m=pd.read_csv("data/raw/ccle/CCLE_metabolomics_20190502.csv").set_index("DepMap_ID");c=pd.read_csv("data/raw/ccle/CCLE_GlobalChromatinProfiling_20181130.csv").set_index("BroadID")
gl=Tc[(Tc.OncotreeLineage=="CNS/Brain")&Tc.OncotreePrimaryDisease.fillna("").str.contains("Glioma")].index
ids=[i for i in gl if i in m.index and i in c.index];print("glioma lines with metabolome+histone:",len(ids))
marks=[x for x in c.columns if x.startswith("H") and "ac1" in x]
rows=[]
for met in ["pantothenate","3-phosphoglycerate","citrate","acetylcarnitine"]:
    for mk in marks:
        o=pd.DataFrame({"a":m.loc[ids,met],"b":c.loc[ids,mk]}).dropna()
        if len(o)>=20:r,p=stats.spearmanr(o.a,o.b);rows.append((met,mk,len(o),r,p))
C=pd.DataFrame(rows,columns=["metabolite","mark","n","rho","p"]);C["q"]=bh(C.p);C.to_csv("matrices/ccle_glioma_metabolite_vs_histone_marks.csv",index=False)
print("tests:",len(C));print(C.sort_values("p").head(10).round(3).to_string(index=False))
for met in ["pantothenate","3-phosphoglycerate"]:
    s2=C[C.metabolite==met];print(f"  {met}: median rho across {len(s2)} marks = {s2.rho.median():+.2f}; marks with rho>0: {(s2.rho>0).sum()}/{len(s2)}")
Tg=Tc.loc[ids];print("TP53-mut share in glioma lines:",round(Tg.tp53_mut.astype(float).mean(),2),"| p53_score validation (mut vs wt) in glioma lines:",f"{Tg.p53_score[Tg.tp53_mut==True].median()-Tg.p53_score[Tg.tp53_mut==False].median():+.2f}")
