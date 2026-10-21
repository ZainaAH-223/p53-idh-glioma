"""Does tissue composition (immune / vascular / normal-brain RNA signatures) explain hist_idx vs p53_score? Run from milestone1/."""
import pandas as pd, numpy as np
from scipy import stats
X=pd.read_csv("matrices/cptac_matched_sample_feature_matrix.csv",index_col="case_id")
D=pd.read_csv("matrices/p53_proxy_case_table.csv",index_col=0)
sub=pd.read_csv("matrices/all_subtypes.v5.1.tsv",sep="\t",index_col=0)
rna=pd.read_csv("data/raw/cptac_gbm_extra/HS_CPTAC_GBM_rnaseq_fpkm_uq_log2.cct",sep="\t",index_col=0)
SIG={"immune":["PTPRC","CD68","CD14","ITGAM","CD3E","CD8A","CD163"],
     "vascular":["PECAM1","VWF","COL1A1","COL1A2","PDGFRB"],
     "normal_brain":["SYT1","SNAP25","RBFOX3","GAD1","SLC17A7"]}
def z(df):return (df-df.mean())/df.std()
for k,g in SIG.items():
    g=[x for x in g if x in rna.index];D[k]=z(rna.loc[g,D.index].T).mean(axis=1)
D["idh_mut"]=(sub.loc[D.index,"multiomic"]=="IDH mutant")
rk=lambda s:s.rank()
def partial(x,y,zs,d):
    d=d[[x,y]+zs].dropna();R=d.rank();A=np.c_[np.ones(len(R)),R[zs].values]
    rx=R[x]-A@np.linalg.lstsq(A,R[x],rcond=None)[0];ry=R[y]-A@np.linalg.lstsq(A,R[y],rcond=None)[0]
    return stats.pearsonr(rx,ry)[0],len(d)
print("IDH-mut vs wt p53_score median diff:",round(D.p53_score[D.idh_mut].median()-D.p53_score[~D.idh_mut].median(),2),
      "| hist_idx diff:",round(D.hist_idx[D.idh_mut].median()-D.hist_idx[~D.idh_mut].median(),2))
print("\nSignature correlations (Spearman):")
for s in SIG:
    for v in ["hist_idx","p53_score","pg3","me3_k181"]:
        d=D[[s,v]].dropna();r,p=stats.spearmanr(d[s],d[v]);print(f"  {s:12s} vs {v:9s} rho={r:+.2f} p={p:.2g} n={len(d)}")
cov=list(SIG)
print("\nhist_idx vs p53_score raw:",round(stats.spearmanr(D.hist_idx,D.p53_score)[0],3))
for c in [["immune"],["vascular"],["normal_brain"],cov,cov+["tp53_mut"]]:
    D2=D.copy();D2["tp53_mut"]=D2.tp53_mut.astype(int);r,n=partial("hist_idx","p53_score",c,D2);print(f"  adj for {c}: partial rho={r:+.3f} n={n}")
print("\nME3 K181 vs 3PG:")
D2=D.copy();print("  raw",round(stats.spearmanr(*D[["me3_k181","pg3"]].dropna().values.T)[0],3))
r,n=partial("me3_k181","pg3",cov,D2);print(f"  adj composition: partial rho={r:+.3f} n={n}")
print("\n3PG vs p53/hist adjusted for composition:")
for y in ["hist_idx","p53_score"]:
    r,n=partial("pg3",y,cov,D2);print(f"  pg3 vs {y}: {r:+.3f} n={n}")
D.to_csv("matrices/p53_proxy_case_table_with_composition.csv")
