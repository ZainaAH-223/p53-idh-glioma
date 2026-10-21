"""Pantothenic acid vs histone acetylation in CPTAC glioma; where IDH-mutant glioma data exist in CPTAC and CCLE. Run from milestone1/."""
import pandas as pd, numpy as np
from scipy import stats
X=pd.read_csv("matrices/cptac_matched_sample_feature_matrix.csv",index_col="case_id")
D=pd.read_csv("matrices/p53_proxy_case_table_with_composition.csv",index_col=0)
sub=pd.read_csv("matrices/all_subtypes.v5.1.tsv",sep="\t",index_col=0)
D["idh_mut"]=(sub.loc[D.index,"multiomic"]=="IDH mutant")
D["pant"]=X["metabolite:pantothenic acid"]
cov=["immune","vascular","normal_brain","prolif"]
def partial(x,y,zs,d):
    d=d[[x,y]+zs].dropna();R=d.rank();A=np.c_[np.ones(len(R)),R[zs].values]
    rx=R[x]-A@np.linalg.lstsq(A,R[x],rcond=None)[0];ry=R[y]-A@np.linalg.lstsq(A,R[y],rcond=None)[0]
    return stats.pearsonr(rx,ry)
print("== CPTAC glioma: pantothenic acid (n with value:",D.pant.notna().sum(),")")
for y in ["hist_idx","p53_score"]:
    r,p=stats.spearmanr(*D[["pant",y]].dropna().values.T);ra,pa=partial("pant",y,cov,D)
    print(f"  pant vs {y}: rho={r:+.3f} p={p:.2g} | adj composition+prolif {ra:+.3f} p={pa:.2g}")
for lab,d in [("TP53 wt",D[~D.tp53_mut]),("TP53 mut",D[D.tp53_mut])]:
    r,p=stats.spearmanr(*d[["pant","hist_idx"]].dropna().values.T);print(f"  pant vs hist_idx [{lab}] rho={r:+.3f} p={p:.2g} n={d[['pant','hist_idx']].dropna().shape[0]}")
print("  IDH-mut vs wt pantothenic acid: median diff",round(D.pant[D.idh_mut].median()-D.pant[~D.idh_mut].median(),2),"p=",round(stats.mannwhitneyu(D.pant[D.idh_mut].dropna(),D.pant[~D.idh_mut].dropna())[1],3))
print("\n== CPTAC glioma IDH summary: IDH-mut n =",D.idh_mut.sum(),"of",len(D),"| hist_idx MWU p=",round(stats.mannwhitneyu(D.hist_idx[D.idh_mut],D.hist_idx[~D.idh_mut])[1],3),"| p53_score p=",round(stats.mannwhitneyu(D.p53_score[D.idh_mut],D.p53_score[~D.idh_mut])[1],3),"| prolif p=",round(stats.mannwhitneyu(D.prolif[D.idh_mut],D.prolif[~D.idh_mut])[1],3))
T=pd.read_csv("matrices/ccle_p53_split_table.csv",index_col=0)
g=T[T.OncotreeLineage=="CNS/Brain"]
print("\n== CCLE CNS/Brain lines:",len(g),"| with metabolome+histone:",len(g.dropna(subset=['pg3','acidx'])),"| IDH hotspot:",int(g.idh_hot.sum()),"| IDH hotspot with metabolome+histone:",int(g[g.idh_hot].dropna(subset=['pg3','acidx']).shape[0]))
print(g[g.idh_hot][["OncotreePrimaryDisease","tp53_mut","p53_score","pg3","pantothenate","twohg","acidx"]].round(2).to_string())
print("all-lineage IDH hotspot lines with metabolome+histone:",int(T[T.idh_hot].dropna(subset=['pg3','acidx']).shape[0]), "| lineages:",T[T.idh_hot].OncotreeLineage.value_counts().to_dict())
