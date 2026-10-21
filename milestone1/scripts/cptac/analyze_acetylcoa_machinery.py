"""Acetyl-CoA supply enzymes and p53-acetylation writers/erasers vs histone index and p53-output score. Run from milestone1/."""
import pandas as pd, numpy as np
from scipy import stats
D=pd.read_csv("matrices/p53_proxy_case_table_with_composition.csv",index_col=0)
rna=pd.read_csv("data/raw/cptac_gbm_extra/HS_CPTAC_GBM_rnaseq_fpkm_uq_log2.cct",sep="\t",index_col=0)
P=pd.read_csv("data/raw/cptac_gbm/Proteome/CPTAC3_Glioblastoma_Multiforme_Proteome.tmt11.tsv",sep="\t",index_col=0)
amap=pd.read_csv("matrices/cptac_aliquot_sample_map.csv")
a2c=dict(zip(amap["Aliquot ID"],amap["Case ID (Participant ID)"]))
cols={c:a2c[c.split(" ")[0]] for c in P.columns if c.endswith(" Log Ratio") and not c.startswith("Unshared") and c.split(" ")[0] in a2c}
P=P[list(cols)].rename(columns=cols); P=P.T[~P.T.index.duplicated()].T
GROUPS={"acetyl-CoA supply":["ACLY","ACSS2","PDHA1","PDHB","DLAT","CS","SLC25A1","ACACA","ACAT1"],
        "writers (p53 acetyltransferases)":["EP300","CREBBP","KAT2B","KAT5","KAT6A"],
        "erasers (deacetylases)":["SIRT1","SIRT2","HDAC1","HDAC2","HDAC3","HDAC6"],
        "p53 regulators":["MDM2","MDM4","TP53"]}
cov=["immune","vascular","normal_brain"]
def partial(x,y,zs,d):
    d=d[[x,y]+zs].dropna();R=d.rank();A=np.c_[np.ones(len(R)),R[zs].values]
    rx=R[x]-A@np.linalg.lstsq(A,R[x],rcond=None)[0];ry=R[y]-A@np.linalg.lstsq(A,R[y],rcond=None)[0]
    return stats.pearsonr(rx,ry)
def bh(p):
    p=np.array(p);o=np.argsort(p);q=p[o]*len(p)/(np.arange(len(p))+1);q=np.minimum.accumulate(q[::-1])[::-1];out=np.empty_like(q);out[o]=np.minimum(q,1);return out
rows=[]
for grp,genes in GROUPS.items():
    for g in genes:
        for layer,M in [("RNA",rna),("protein",P)]:
            if g not in M.index:continue
            v=M.loc[g].reindex(D.index);d=D.copy();d["g"]=v
            for y in ["hist_idx","p53_score"]:
                dd=d[["g",y]].dropna()
                if len(dd)<30:continue
                r,p=stats.spearmanr(dd.g,dd[y]);ra,pa=partial("g",y,cov,d)
                rows.append((grp,g,layer,y,len(dd),r,p,ra,pa))
R=pd.DataFrame(rows,columns=["group","gene","layer","outcome","n","rho","p","rho_adj_composition","p_adj"])
R["q_BH_adj"]=bh(R.p_adj);R.to_csv("matrices/acetylcoa_machinery_correlations.csv",index=False)
pd.set_option("display.width",200)
print("Tests:",len(R),"| protein genes found:",sorted(set(R[R.layer=='protein'].gene)))
print("\nTop by adjusted p:");print(R.sort_values("p_adj").head(14)[["group","gene","layer","outcome","n","rho","rho_adj_composition","p_adj","q_BH_adj"]].round(3).to_string(index=False))
print("\nSupply enzymes -> histone idx (RNA, adj):");print(R[(R.group=="acetyl-CoA supply")&(R.outcome=="hist_idx")&(R.layer=="RNA")][["gene","rho","rho_adj_composition","p_adj"]].round(3).to_string(index=False))
print("\nWriters/erasers -> p53_score (RNA, adj):");print(R[R.group.str.startswith(("writers","erasers"))&(R.outcome=="p53_score")&(R.layer=="RNA")][["gene","rho","rho_adj_composition","p_adj"]].round(3).to_string(index=False))
