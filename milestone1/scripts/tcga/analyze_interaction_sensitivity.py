"""Which analysis choice drives selectivity? Gene set (11 vs 6 metabolic genes) x neuronal covariate x proliferation set.
Interaction computed correctly as OLS on the within-tumour contrast (canonical - metabolic), HC3. TCGA TP53-wt. Run from milestone1/."""
import glob, numpy as np, pandas as pd, statsmodels.formula.api as smf
CAN=["CDKN1A","MDM2","BAX","BBC3","PMAIP1","GADD45A"]
MET6=["SLC7A11","TIGAR","C12orf5","GLS2","SESN1","SESN2"]
MET11=["TIGAR","C12orf5","SCO2","GLS2","SESN1","SESN2","RRM2B","FDXR","TP53I3","PANK1","LPIN1","ALDH4A1"]
PROL=["MKI67","PCNA","TOP2A","MCM2","MCM3","MCM7","RRM2","TYMS","CCNB1"];NEU=["SNAP25","SYT1","RBFOX3","NEFL","NEFM","SYN1","GAD1","SLC17A7"]
R=pd.read_csv(glob.glob("data/raw/tcga_gbmlgg/*RSEM_log2*")[0],sep="\t",index_col=0)
D=pd.read_csv("matrices/tcga_p53_idh_table_with_clinical.csv",index_col=0);ids=[i for i in D.index if i in R.columns];D=D.loc[ids]
def sc(g):
    g=[x for x in g if x in R.index];Z=R.loc[g,ids].astype(float);Z=Z.sub(Z.mean(1),axis=0).div(Z.std(1),axis=0);return Z.mean()
D["can"]=sc(CAN);D["m6"]=sc(MET6);D["m11"]=sc(MET11);D["prolif_c"]=sc(PROL);D["neuronal"]=sc(NEU);D["IDH"]=D.idh.astype(int)
print("corr neuronal vs: can %.2f m6 %.2f m11 %.2f | IDH-mut vs wt neuronal diff %.2f"%(D.neuronal.corr(D.can),D.neuronal.corr(D.m6),D.neuronal.corr(D.m11),D.neuronal[D.idh].median()-D.neuronal[~D.idh].median()))
for g in ["SLC7A11","GLS2","SESN1","SESN2","C12orf5"]:
    print(f"  {g:8s} corr with neuronal {R.loc[g,ids].astype(float).corr(D.neuronal):+.2f}")
rows=[]
for lab,d,base in [("TP53-wt",D[~D.tp53],"gbm + age + male"),("TP53-wt LGG",D[(~D.tp53)&(D.gbm==0)],"age + male")]:
    for met in ["m11","m6"]:
        for adj in ["none",base+" + prolif",base+" + prolif_c",base+" + prolif_c + neuronal"]:
            d2=d.dropna(subset=["age","male"]).assign(contrast=lambda x:x.can-x[met])
            rhs="IDH" if adj=="none" else "IDH + "+adj
            fc=smf.ols(f"can ~ {rhs}",data=d2).fit(cov_type="HC3").params.IDH;fm=smf.ols(f"{met} ~ {rhs}",data=d2).fit(cov_type="HC3").params.IDH
            fi=smf.ols(f"contrast ~ {rhs}",data=d2).fit(cov_type="HC3")
            rows.append((lab,met,adj.replace(base,"base"),round(fc,3),round(fm,3),round(fi.params.IDH,3),f"{fi.pvalues.IDH:.2g}"))
print(pd.DataFrame(rows,columns=["cohort","metabolic_set","adjustment","IDH_canon","IDH_metab","interaction","p"]).to_string(index=False))

print("\nPer-gene IDH effect, TP53-wt, adjusted (gbm+age+male+prolif_c), z-scored expression:")
d=D[~D.tp53].dropna(subset=["age","male"])
for g in CAN+["SLC7A11","C12orf5","GLS2","SESN1","SESN2","SCO2","RRM2B","FDXR","TP53I3","PANK1","LPIN1","ALDH4A1"]:
    if g not in R.index: continue
    v=R.loc[g,d.index].astype(float);d2=d.assign(y=(v-v.mean())/v.std())
    f=smf.ols("y ~ IDH + gbm + age + male + prolif_c",data=d2).fit(cov_type="HC3")
    print(f"  {g:8s} {'canon' if g in CAN else 'metab'} IDH {f.params.IDH:+.2f} p={f.pvalues.IDH:.1g}")
d2=d.assign(m4=sc(["SLC7A11","C12orf5","SESN1","SESN2"]).reindex(d.index))
d2["c4"]=d2.can-d2.m4
fi=smf.ols("c4 ~ IDH + gbm + age + male + prolif_c",data=d2).fit(cov_type="HC3");print(f"\n6-gene set without GLS2, adjusted: interaction {fi.params.IDH:+.3f} p={fi.pvalues.IDH:.2g}")
