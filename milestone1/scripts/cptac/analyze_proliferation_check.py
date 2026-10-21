"""Does proliferation explain hist_idx vs p53_score and the writer/eraser links? Run from milestone1/."""
import pandas as pd, numpy as np
from scipy import stats
D=pd.read_csv("matrices/p53_proxy_case_table_with_composition.csv",index_col=0)
rna=pd.read_csv("data/raw/cptac_gbm_extra/HS_CPTAC_GBM_rnaseq_fpkm_uq_log2.cct",sep="\t",index_col=0)
P=pd.read_csv("data/raw/cptac_gbm/Proteome/CPTAC3_Glioblastoma_Multiforme_Proteome.tmt11.tsv",sep="\t",index_col=0)
amap=pd.read_csv("matrices/cptac_aliquot_sample_map.csv");a2c=dict(zip(amap["Aliquot ID"],amap["Case ID (Participant ID)"]))
cols={c:a2c[c.split(" ")[0]] for c in P.columns if c.endswith(" Log Ratio") and not c.startswith("Unshared") and c.split(" ")[0] in a2c}
P=P[list(cols)].rename(columns=cols); P=P.T[~P.T.index.duplicated()].T
PROL=["MKI67","PCNA","TOP2A","MCM2","CCNB1","CDK1","AURKA","BIRC5","UBE2C","CENPF"]
g=[x for x in PROL if x in rna.index];R=rna.loc[g,D.index].T;D["prolif"]=((R-R.mean())/R.std()).mean(axis=1)
print("proliferation genes:",g)
def partial(x,y,zs,d):
    d=d[[x,y]+zs].dropna();R=d.rank();A=np.c_[np.ones(len(R)),R[zs].values]
    rx=R[x]-A@np.linalg.lstsq(A,R[x],rcond=None)[0];ry=R[y]-A@np.linalg.lstsq(A,R[y],rcond=None)[0]
    return stats.pearsonr(rx,ry)
print("\nprolif vs: ",{v:(round(stats.spearmanr(D.prolif,D[v])[0],2)) for v in ["hist_idx","p53_score","pg3","me3_k181"] if D[v].notna().sum()>40})
comp=["immune","vascular","normal_brain"]
print("\nhist_idx vs p53_score (raw -0.53):")
for name,c in [("composition",comp),("prolif",["prolif"]),("composition+prolif",comp+["prolif"]),("composition+prolif+TP53mut",comp+["prolif","tp53_mut"])]:
    d=D.copy();d["tp53_mut"]=d.tp53_mut.astype(int);r,p=partial("hist_idx","p53_score",c,d);print(f"  adj {name:28s} partial rho={r:+.3f} p={p:.2g}")
print("\nME3 K181 vs 3PG adj composition+prolif:",round(partial("me3_k181","pg3",comp+["prolif"],D)[0],3))
print("\nWriter/eraser protein vs hist_idx, adjusting composition+prolif:")
for gene in ["EP300","CREBBP","KAT5","HDAC2","HDAC3","SIRT1"]:
    d=D.copy();d["g"]=P.loc[gene].reindex(D.index);r,p=partial("g","hist_idx",comp+["prolif"],d);r0=stats.spearmanr(*d[["g","hist_idx"]].dropna().values.T)[0];print(f"  {gene:7s} raw {r0:+.2f} -> adj {r:+.2f} (p={p:.2g})")
print("\nCREBBP/HDAC6 RNA vs p53_score adj composition+prolif:")
for gene in ["CREBBP","HDAC6","HDAC2"]:
    d=D.copy();d["g"]=rna.loc[gene].reindex(D.index);r,p=partial("g","p53_score",comp+["prolif"],d);print(f"  {gene:7s} adj {r:+.2f} (p={p:.2g})")
print("\nIDH-mut vs wt prolif median diff:",round(D.prolif[D.idh_mut].median()-D.prolif[~D.idh_mut].median(),2),"p=",round(stats.mannwhitneyu(D.prolif[D.idh_mut],D.prolif[~D.idh_mut])[1],3))
D.to_csv("matrices/p53_proxy_case_table_with_composition.csv")
